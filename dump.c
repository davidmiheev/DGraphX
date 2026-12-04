// Headless dump: golden data for the Rust port (https://github.com/davidmiheev/dgx).
//
//   DGRAPHX_DUMP=<dir> ./DGraphX
//
// replays a scene script (dump-scenes.txt, or the file named by
// DGRAPHX_DUMP_SCENES) through the real key and mouse handlers instead of
// waiting for input, and writes
//
//   <dir>/scenes.txt              a copy of the script
//   <dir>/images/<scene>.ppm      the frame (binary PPM, P6)
//   <dir>/numeric/<scene>.txt     state, camera and per-variant data
//   <dir>/numeric/expressions.txt the default expressions sampled on fixed grids
//
// Script commands, one per line ('#' starts a comment):
//
//   key <keysym> [count]                       press a key (an X keysym name)
//   drag <button> <x> <y> <dx> <dy> <steps>    press at (x, y), move to
//                                              (x + dx*i/steps, y + dy*i/steps)
//                                              for i = 1..steps, release
//   scroll up|down [count]                     mouse wheel at the window centre
//   shot <scene>                               full-quality frame and data
//   coarse <scene>                             the same, as a coarse frame
//   raster <scene>                             like shot, and also writes the
//                                              rasterizer's input and output:
//                                              fb/<scene>.cmds (commands, light,
//                                              palette), fb/<scene>.ppm (colour
//                                              buffer, no text), fb/<scene>.depth
//                                              (f32 depth); format in Xfun.c
//   bench <scene> [frames]                     time <frames> (30 if not given)
//                                              full-quality frames, then as many
//                                              coarse ones, each after one frame
//                                              not timed; every frame ends when
//                                              the X server has drawn it (XSync).
//                                              Appends the median and the fastest
//                                              of each to <dir>/bench.txt, in ms
//
// Every input that asks for a redraw is followed by a full-quality redraw, as
// the interactive loop does once input stops.

#include "DGraphX.h"
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#define DUMP_PATH 4096
#define DUMP_LINE 512

typedef struct {
  const char *dir;
  void (*draw) (double*, int*, double, double);
  int (*key) (int);
  MouseEventFunc mouse;
  double *x;
  int *n;
  double a, b;
  const char *script;
  int line;
  FILE *bench;
} DumpCtx;

// Numeric golden format: a block per value, "<name> <rows> <cols>" followed by
// <rows> lines of <cols> space-separated numbers. Numbers are printed with 17
// significant digits (exact round trip); NaN and infinities as nan, inf, -inf.
void GoldenWrite (FILE *f, const char *name, int rows, int cols, const double *v) {
  fprintf (f, "%s %d %d\n", name, rows, cols);
  for (int i = 0; i < rows; i++) {
    for (int j = 0; j < cols; j++) {
      double x = v[i*cols + j];
      if (j) fputc (' ', f);
      if (isnan (x)) fputs ("nan", f);
      else if (isinf (x)) fputs (x > 0 ? "inf" : "-inf", f);
      else fprintf (f, "%.17g", x);
    }
    fputc ('\n', f);
  }
}

void GoldenScalar (FILE *f, const char *name, double v) {
  GoldenWrite (f, name, 1, 1, &v);
}

static int dumpError (const DumpCtx *c, const char *msg, const char *arg) {
  if (c->line > 0)
    fprintf (stderr, "[DGraphX] dump: %s:%d: %s%s%s\n", c->script, c->line, msg,
	     arg ? " " : "", arg ? arg : "");
  else
    fprintf (stderr, "[DGraphX] dump: %s%s%s\n", msg, arg ? " " : "", arg ? arg : "");
  return DUMP_ERR;
}

static int makeDir (const char *path) {
  return mkdir (path, 0777) == 0 || errno == EEXIST;
}

static void redraw (DumpCtx *c) {
  c->draw (c->x, c->n, c->a, c->b);
}

// A scene name becomes a file name: keep it to [A-Za-z0-9._-], no leading dot.
static int validName (const char *s) {
  if (!*s || *s == '.') return 0;
  for (; *s; s++)
    if (!(('a' <= *s && *s <= 'z') || ('A' <= *s && *s <= 'Z') ||
	  ('0' <= *s && *s <= '9') || *s == '.' || *s == '_' || *s == '-'))
      return 0;
  return 1;
}

enum { SHOT_FULL, SHOT_COARSE, SHOT_RASTER };

static int shot (DumpCtx *c, const char *name, int kind) {
  char path[DUMP_PATH];
  FILE *f;
  int coarse = kind == SHOT_COARSE;

  if (!validName (name)) return dumpError (c, "bad scene name", name);
  if (kind == SHOT_RASTER) {
    snprintf (path, sizeof path, "%s/fb/%s", c->dir, name);
    FB_DumpNextFlush (path);
  }
  interactive = coarse;
  redraw (c);
  interactive = 0;
  if (kind == SHOT_RASTER) {
    int state = FB_DumpDone ();
    if (state == 0) return dumpError (c, "no 3D frame was drawn for raster scene", name);
    if (state < 0) return dumpError (c, "cannot write the rasterizer dump of", name);
  }

  snprintf (path, sizeof path, "%s/images/%s.ppm", c->dir, name);
  if (WSaveFramePPM (path)) return dumpError (c, "cannot write", path);

  snprintf (path, sizeof path, "%s/numeric/%s.txt", c->dir, name);
  if (!(f = fopen (path, "w"))) return dumpError (c, "cannot write", path);
  fprintf (f, "# DGraphX golden v1\n# scene %s%s\n", name, coarse ? " (coarse frame)" : "");
  DumpAppState (f, c->x, *c->n);
  DumpCamera (f);
  if (fclose (f)) return dumpError (c, "cannot write", path);
  return 0;
}

#define BENCH_MAX 1000

static int compareDouble (const void *p, const void *q) {
  double a = *(const double *)p, b = *(const double *)q;
  return (a > b) - (a < b);
}

// Time `frames` redraws at the current quality, after one not timed, each
// until the X server has drawn it; ms in t[0..frames-1], sorted.
static void timeFrames (DumpCtx *c, int frames, double *t) {
  redraw (c);
  WSync ();
  for (int i = 0; i < frames; i++) {
    struct timespec t0, t1;
    clock_gettime (CLOCK_MONOTONIC, &t0);
    redraw (c);
    WSync ();
    clock_gettime (CLOCK_MONOTONIC, &t1);
    t[i] = (t1.tv_sec - t0.tv_sec)*1e3 + (t1.tv_nsec - t0.tv_nsec)/1e6;
  }
  qsort (t, frames, sizeof *t, compareDouble);
}

static int bench (DumpCtx *c, const char *name, const char *count) {
  static double full[BENCH_MAX], coarse[BENCH_MAX];
  char path[DUMP_PATH], *end = NULL;
  long frames = count ? strtol (count, &end, 10) : 30;

  if (!validName (name)) return dumpError (c, "bad scene name", name);
  if ((count && *end) || frames < 1 || frames > BENCH_MAX) return dumpError (c, "bad frame count", count);
  if (!c->bench) {
    snprintf (path, sizeof path, "%s/bench.txt", c->dir);
    if (!(c->bench = fopen (path, "w"))) return dumpError (c, "cannot write", path);
    fprintf (c->bench, "# DGraphX frame times in ms, %dx%d, %ld processors: the median and the\n"
	     "# fastest of the frames timed at each quality, each ended by XSync\n"
	     "# scene frames full-median full-min coarse-median coarse-min\n",
	     width, height, sysconf (_SC_NPROCESSORS_ONLN));
  }
  timeFrames (c, (int)frames, full);
  interactive = 1;
  timeFrames (c, (int)frames, coarse);
  interactive = 0;
  redraw (c);
  fprintf (c->bench, "%s %ld %.3f %.3f %.3f %.3f\n", name, frames,
	   full[frames/2], full[0], coarse[frames/2], coarse[0]);
  printf ("[DGraphX] bench %s: full %.1f ms, coarse %.1f ms (median of %ld)\n", name,
	  full[frames/2], coarse[frames/2], frames);
  return 0;
}

static int pressKey (DumpCtx *c, const char *name, int count) {
  KeySym sym = XStringToKeysym (name);
  if (sym == NoSymbol) return dumpError (c, "unknown keysym", name);
  // 'i' reads a new expression from stdin, which would block the dump.
  if (sym == XK_i || sym == XK_I || sym == XK_q || sym == XK_Q)
    return dumpError (c, "key not allowed in a dump:", name);
  for (int i = 0; i < count; i++)
    if (c->key ((int)sym) == KEY_PRESS_EXPOSE) redraw (c);
  return 0;
}

static void mouseEvent (DumpCtx *c, int type, int x, int y, int button) {
  if (c->mouse && c->mouse (type, x, y, button) == KEY_PRESS_EXPOSE) redraw (c);
}

static int runLine (DumpCtx *c, char *line) {
  char *cmd, *arg, *save = NULL;
  char *hash = strchr (line, '#');
  if (hash) *hash = '\0';
  if (!(cmd = strtok_r (line, " \t\r\n", &save))) return 0;
  arg = strtok_r (NULL, " \t\r\n", &save);

  if (!strcmp (cmd, "shot") || !strcmp (cmd, "coarse") || !strcmp (cmd, "raster")) {
    if (!arg) return dumpError (c, "missing scene name", NULL);
    return shot (c, arg, !strcmp (cmd, "coarse") ? SHOT_COARSE
                         : !strcmp (cmd, "raster") ? SHOT_RASTER : SHOT_FULL);
  }
  if (!strcmp (cmd, "bench")) {
    if (!arg) return dumpError (c, "missing scene name", NULL);
    return bench (c, arg, strtok_r (NULL, " \t\r\n", &save));
  }
  if (!strcmp (cmd, "key")) {
    char *cnt = strtok_r (NULL, " \t\r\n", &save);
    int count = cnt ? atoi (cnt) : 1;
    if (!arg) return dumpError (c, "missing keysym", NULL);
    if (count < 1) return dumpError (c, "bad count", cnt);
    return pressKey (c, arg, count);
  }
  if (!strcmp (cmd, "scroll")) {
    char *cnt = strtok_r (NULL, " \t\r\n", &save);
    int count = cnt ? atoi (cnt) : 1, button;
    if (!arg) return dumpError (c, "missing direction", NULL);
    if (!strcmp (arg, "up")) button = Button4;
    else if (!strcmp (arg, "down")) button = Button5;
    else return dumpError (c, "scroll direction must be up or down, not", arg);
    if (count < 1) return dumpError (c, "bad count", cnt);
    for (int i = 0; i < count; i++) {
      mouseEvent (c, ButtonPress, width/2, height/2, button);
      mouseEvent (c, ButtonRelease, width/2, height/2, button);
    }
    return 0;
  }
  if (!strcmp (cmd, "drag")) {
    int v[6], k = 0;
    for (char *t = arg; t && k < 6; t = strtok_r (NULL, " \t\r\n", &save)) {
      char *end;
      long x = strtol (t, &end, 10);
      if (*end) return dumpError (c, "drag needs integers, got", t);
      v[k++] = (int)x;
    }
    if (k != 6) return dumpError (c, "drag needs <button> <x> <y> <dx> <dy> <steps>", NULL);
    if (v[0] < 1 || v[0] > 3 || v[5] < 1) return dumpError (c, "bad drag button or steps", NULL);
    mouseEvent (c, ButtonPress, v[1], v[2], v[0]);
    for (int i = 1; i <= v[5]; i++)
      mouseEvent (c, MotionNotify, v[1] + v[3]*i/v[5], v[2] + v[4]*i/v[5], 0);
    mouseEvent (c, ButtonRelease, v[1] + v[3], v[2] + v[4], v[0]);
    return 0;
  }
  return dumpError (c, "unknown command", cmd);
}

int DumpScenes (const char *dir, void (*Draw) (double*, int*, double, double),
		int (*Key) (int), MouseEventFunc Mouse, double *x, int *n, double a, double b) {
  DumpCtx c = { dir, Draw, Key, Mouse, x, n, a, b, NULL, 0, NULL };
  char path[DUMP_PATH], line[DUMP_LINE];
  FILE *in, *copy, *f;
  int shots = 0, rc = 0;

  c.script = getenv ("DGRAPHX_DUMP_SCENES");
  if (!c.script || !*c.script) c.script = "dump-scenes.txt";

  snprintf (path, sizeof path, "%s/images", dir);
  if (!makeDir (dir) || !makeDir (path)) return dumpError (&c, "cannot create", path);
  snprintf (path, sizeof path, "%s/numeric", dir);
  if (!makeDir (path)) return dumpError (&c, "cannot create", path);
  snprintf (path, sizeof path, "%s/fb", dir);
  if (!makeDir (path)) return dumpError (&c, "cannot create", path);

  if (!(in = fopen (c.script, "r"))) return dumpError (&c, "cannot read", c.script);
  snprintf (path, sizeof path, "%s/scenes.txt", dir);
  if (!(copy = fopen (path, "w"))) { fclose (in); return dumpError (&c, "cannot write", path); }

  snprintf (path, sizeof path, "%s/numeric/expressions.txt", dir);
  if (!(f = fopen (path, "w"))) { fclose (in); fclose (copy); return dumpError (&c, "cannot write", path); }
  DumpExpressions (f);
  if (fclose (f)) { fclose (in); fclose (copy); return dumpError (&c, "cannot write", path); }

  while (!rc && fgets (line, sizeof line, in)) {
    c.line++;
    if (!strchr (line, '\n') && !feof (in)) { rc = dumpError (&c, "line too long", NULL); break; }
    fputs (line, copy);
    char *t = line + strspn (line, " \t");
    int isShot = !strncmp (t, "shot", 4) || !strncmp (t, "coarse", 6) || !strncmp (t, "raster", 6);
    rc = runLine (&c, line);
    if (!rc && isShot) shots++;
  }
  fclose (in);
  if (fclose (copy) && !rc) rc = dumpError (&c, "cannot write scenes.txt", NULL);
  if (c.bench && fclose (c.bench) && !rc) rc = dumpError (&c, "cannot write bench.txt", NULL);
  if (!rc) printf ("[DGraphX] dump: %d scenes written to %s\n", shots, dir);
  return rc;
}
