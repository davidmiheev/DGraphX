// DGraphX -- free grapher, version 0.1
//
// David Miheev 7/18/19


#ifndef DGRAPHX_H
#define DGRAPHX_H

#include <X11/keysym.h>
#include <X11/Xlib.h>
#include <stdio.h>
 
typedef struct {
  unsigned long black;
  unsigned long blue;
  unsigned long green; 
  unsigned long cyan;
  unsigned long red;
  unsigned long magenta;
  unsigned long brown;
  unsigned long light_gray;
  unsigned long dark_gray;
  unsigned long light_blue;
  unsigned long light_green;
  unsigned long light_cyan;
  unsigned long yellow;
  unsigned long white;
} COLORS;

//======= Colors ===================================
#define BLACK           (rColors.black)
#define BLUE            (rColors.blue)
#define GREEN           (rColors.green)
#define CYAN            (rColors.cyan)
#define RED             (rColors.red)
#define MAGENTA         (rColors.magenta)
#define BROWN           (rColors.brown)
#define DARKGRAY        (rColors.dark_gray)
#define LIGHTGRAY       (rColors.light_gray)
#define LIGHTBLUE       (rColors.light_blue)
#define LIGHTGREEN      (rColors.light_green)
#define LIGHTCYAN       (rColors.light_cyan)
#define YELLOW          (rColors.yellow)
#define WHITE           (rColors.white)
//================================================

//======= Fonts ====================================================
#define HELVETICA16 "-adobe-helvetica-medium-o-normal-*-16-*-*-*-*-*-*-*"
#define HELVETICA12 "-adobe-helvetica-medium-o-normal-*-12-*-*-*-*-*-*-*"
//========================================================================

//======= Styles ==============
#define SOLID LineSolid
#define DASH LineOnOffDash
//=============================

#define INIT_SCALE 0.01

//======= Global data =========
extern COLORS rColors;
extern int width;
extern int height;
extern double xc, yc;
extern double xmin, xmax, ymin, ymax;
extern int x_0, y_0;
//=============================

#define KEY_PRESS_NOTHING	0
#define KEY_PRESS_EXPOSE	1	
#define KEY_PRESS_QUIT		( -1 )

typedef int (*MouseEventFunc) (int type, int x, int y, int button);

typedef struct {
    double x;
    double y;
} Point;

typedef  struct {
    double z;
    int num;
} Pair;

typedef struct {
    double vertex[3][10];
    int n;
} Face;

typedef struct {
    double x;
    double y;
    double z;
    double t;
    int data;
    int data_1;
} vertex;

typedef struct {
    double vert[4][3];
    double normal[3];
    double z;
    int n;
} polygon;

extern int renderEpoch;
extern int interactive;
extern int refineEnabled;
extern int phongEnabled;
extern int gridEnabled;

int DrawWindow (void (*DrawWindowContent) (double*,int*,double,double),
		int (*KeyPressFunction) (int), MouseEventFunc MouseFunc, double*, int*,double,double);


void WDrawString (const char *string, int x, int y);
void WDrawPoint (int x, int y);
void DrawPoint(int x, int y,int d);
void WDrawLine (int x_start, int y_start, int x_end, int y_end);
void WDrawRectangle (int x_top_left, int y_top_left, int x_bottom_right, int y_bottom_right);
void WFillRectangle (int x_top_left, int y_top_left, int x_bottom_right, int y_bottom_right);
void WFillTriangle (int x_1, int y_1, int x_2, int y_2, int x_3, int y_3);
void WFillPolygon (XPoint * points, int num);
void DrawArc(int ,int , unsigned int, unsigned int, int, int);
void DrawLine(double,double,double,double);
void DrawAxes2D();
void DrawAxes(int *n);
void DrawFloorGrid(int *n, double x0, double x1, double y0, double y1, double zlev);
void DrawFloorContours(int *n, double *v, int nxv, int nyc, double dx, double dy,
                       double a, int nlev, double vmin, double vmax, double zlev);
void DrawSurfaceCurves(int *n, double *v, int nxv, int nyc,
                       double dx, double dy, double a, double b, double eps);
void DrawGrid(int mode);
void scale(int mode, double a, double b, double lambda);
void xshift(int mode, double valueOfShift);
void yshift(int mode, double valueOfShift);

void DrawLinear(Point *pt, int n);

void DrawGraph2D(double f(double), double a, double b);

void DrawParametric2D(double (*parf[]) (double), double it, double ft);

void DrawLinear3D(double* a, int n, unsigned long Color, int mode);

void DrawGraph3DX(double a, double b, double (*z[]) (double, double), unsigned long, unsigned long,
                  int, int, int);

void ParametricCurve3D(double (*curvefun[]) (double), double it, double s, int mode);

void ParametricGraph3D(double (*parfun[]) (double, double),
                       unsigned long, unsigned long, double, double, double, double, int, int);

void DrawPolytope(Face *f, int n);

void SetSize();

void SetCentre(double x, double y, double z);
void SetLineWidth(int);

void SetLineStyle(int style);

void WSetFillStyle (int style);
int FB_Begin (unsigned long bg);
void FB_Tri (double, double, double, double, double, double,
	     double, double, double, unsigned long);
void FB_Seg (double, double, double, double, double, double, unsigned long);
void FB_TriA (double, double, double, const float *,
	      double, double, double, const float *,
	      double, double, double, const float *,
	      int, unsigned long (*) (const float *, void *), void *);
void FB_Flush (void);

void SetFont(const char* name);

void WSetColor (unsigned long color);

void WSetTitle (const char *s);

XPoint invmap(double x, double y);

Point map(int x, int y);
Point ObliqueProjection ( double x, double y, double z );
void ChangeCameraPosition(double valueOfShift);
void ChangeScreenPosition(double valueOfShift);
void SetShadingColor(unsigned long color);

void VectorLight(double x, double y, double z);
void InitialPosition ();
void RotateX(int mode);
void RotateY(int mode);
void RotateZ(int mode);
void RotateDrag(double dx, double dy);
void RotateX_Angle(double angle);
void RotateY_Angle(double angle);
void RotateZ_Angle(double angle);
void IdMatrix();

void pallette(unsigned long firstColor, unsigned long secondColor, int modeColor, int size);
int WGetColor (unsigned int, unsigned int, unsigned int, unsigned long*);
void QueryColor(XColor *color);

void InitKey();

//======= Headless dump (golden data for the Rust port, see dump.c) =======
int DumpScenes (const char *dir, void (*Draw) (double*, int*, double, double),
		int (*Key) (int), MouseEventFunc Mouse, double *x, int *n, double a, double b);
void GoldenWrite (FILE *f, const char *name, int rows, int cols, const double *v);
void GoldenScalar (FILE *f, const char *name, double v);
int WSaveFramePPM (const char *path);                 // Xfun.c
void WSync (void);                                    // Xfun.c: wait for the X server to draw
void FB_DumpNextFlush (const char *prefix);           // Xfun.c: arm the rasterizer dump
int FB_DumpDone (void);                               // Xfun.c: 1 written, 0 none, -1 failed
unsigned int WPixelToRGB (unsigned long pixel);       // Xfun.c
int ShaderId (unsigned long (*shade) (const float *, void *));   // DX.c
void ShadingState (float light[3], const unsigned long **palette); // DX.c
void GeomArm (int on);                                // DX.c: record the geometry
int DumpGeometry (const char *path);                  // DX.c: write it
void DumpCamera (FILE *f);                            // DX.c
void DumpGrid (FILE *f);                              // DX.c
void DumpAppState (FILE *f, const double *x, int n);  // DGraphX.c
void DumpExpressions (FILE *f);                       // DGraphX.c

#define X11_ERR_1	1
#define X11_ERR_2	2
#define X11_ERR_3	3
#define X11_ERR_4	4
#define X11_ERR_5	5
#define DUMP_ERR	6


#define X11_ERR_MSG_1	"Cannot connect to the X server :("
#define X11_ERR_MSG_2	"Not enough memory to create X Windows data structures :("
#define X11_ERR_MSG_3	"Cannot allocate enough colors in the X Windows pallete :("
#define X11_ERR_MSG_4	"Cannot allocate enough X bitmaps :("
#define X11_ERR_MSG_5  "Bad Window :("
#define DUMP_ERR_MSG	"Headless dump failed"

#define X11_ERR_MSG_DEF	"Unknown error in an X Windows interface code :("

#endif
