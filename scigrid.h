/*
 *  Scientific arrays: what the files that read them and draw them share.
 *
 *  The same header, sci_select.c and sci_picture.c are in two filters:
 *
 *    scigrid   reads NetCDF classic (sci_nc3.c) and draws (sci_draw.c); it hands
 *              HDF5 files over
 *    libhdf5   reads HDF5 and NetCDF-4 (hdf5_read.c), and writes the array to be
 *              drawn as NetCDF classic (hdf5_grid.c), for scigrid
 *
 *  Nothing here sees GPAC: these files build natively too, which is how the
 *  values are compared with those of other readers.
 */
#ifndef SCIGRID_H
#define SCIGRID_H

#include <stddef.h>
#include <stdint.h>

#define SCI_OK 0
#define SCI_ERR_MALFORMED -1 /* damaged, or cut before the values */
#define SCI_ERR_MEMORY -2
#define SCI_ERR_VARIANT -3 /* not a file, or not a storage, that is read */
#define SCI_ERR_EMPTY -4   /* no array of numbers with two dimensions */
#define SCI_ERR_FILTER -5  /* compressed in a way that is not read */

/* The longest side of the picture, and the length small grids are enlarged to. */
#define SCI_MAX_SIDE 4096
#define SCI_MIN_SIDE 512

typedef struct
{
	unsigned char *rgb; /* width * height * 3 bytes, to be given to free() */
	unsigned int width, height;
	char info[256]; /* the variable drawn, or what was refused */
} SciPicture;

/* sci_draw.c, for NetCDF classic */
int scigrid_draw(const unsigned char *data, size_t size, SciPicture *pic);
/* Whether the file is HDF5, NetCDF-4 included. */
int sci_is_hdf5(const unsigned char *data, size_t size);
/* hdf5_grid.c: the array of an HDF5 file, as NetCDF classic. The result is
 * written into what room() returns, asked for once; NULL is out of memory. */
int hdf5_to_netcdf(const unsigned char *data, size_t size, unsigned char *(*room)(void *udta, size_t size), void *udta, char info[256]);

/* ---- what the readers and sci_grid.c share ---- */

#define SCI_MAX_DIMS 32
#define SCI_MAX_VARS 16384
#define SCI_MAX_MISSING 16

typedef enum
{
	SCI_OTHER = 0, /* text, compounds, ... */
	SCI_INT,
	SCI_UINT,
	SCI_FLOAT
} SciClass;

/* The attributes that count. */
typedef enum
{
	SCI_A_SCALE,
	SCI_A_OFFSET,
	SCI_A_FILL,
	SCI_A_MISSING,
	SCI_A_VALID_MIN,
	SCI_A_VALID_MAX,
	SCI_A_VALID_RANGE,
	SCI_A_UNSIGNED,
	SCI_A_UNITS,
	SCI_A_STANDARD_NAME,
	SCI_A_AXIS,
	SCI_A_BOUNDS,
	SCI_A_COORDINATES,
	SCI_A_CLASS,
	SCI_A_IMAGE_SUBCLASS,
	SCI_A_INTERLACE,
	SCI_A_ORIGIN,
	SCI_A_WHITE_IS_ZERO,
	SCI_A_MINMAX,
	SCI_A_PALETTE,
	SCI_A_NONE
} SciAttr;

typedef struct
{
	char *name; /* for HDF5, the path without its first slash */
	SciClass cls;
	int size; /* bytes of a value */
	int ndims;
	uint64_t dims[SCI_MAX_DIMS];

	/* NetCDF classic */
	uint64_t begin;
	int is_record;
	uint32_t dim_id[2]; /* the last two dimensions */

	/* HDF5 */
	unsigned char token[16];

	/* attributes */
	char *units, *standard_name;
	char *bounds, *coordinates; /* names of other variables */
	char axis;
	int uns; /* _Unsigned: 1 true, -1 false, 0 not there */
	double scale, offset;
	double missing[SCI_MAX_MISSING + 1];
	int nmissing, has_fill;
	double vmin, vmax;       /* -inf, +inf when not given */
	int vmin_flt, vmax_flt; /* given as floating point */

	int is_scale, is_palette, is_image; /* CLASS */
	int subclass;                       /* 0, or 'G', 'B', 'T', 'I' */
	int interlace;                      /* 0, or 'P'ixel, 'L'ine, 'C' (plane) */
	int origin;                         /* bit 0: from the right, bit 1: from the bottom */
	int white_is_zero;
	int has_palette;
	double range[2];
	int has_range;

	int excluded;
} SciVar;

typedef struct SciFile
{
	const unsigned char *data;
	size_t size;
	SciVar *vars;
	int nvars, avars;
	void *priv;
	char *info; /* 256 bytes */

	/* The variable that gives the coordinates of the last (0) or the last but
	 * one (1) dimension: its index, -1 if there is none, -2 if the file says
	 * nothing about the dimensions of this variable. */
	int (*coord)(struct SciFile *f, const SciVar *v, int from_last);
	/* Whether the values can be read, and whether the file is large enough to
	 * hold that many: asked before any memory is taken for them. */
	int (*check)(struct SciFile *f, const SciVar *v, uint64_t total);
	/* count[] values from start[], every step[]; NaN for those that are not in
	 * the file. All of them lie inside dims[]. */
	int (*read)(struct SciFile *f, const SciVar *v, const uint64_t *start, const uint64_t *step, const uint64_t *count, double *out);
	/* The colours of an indexed picture: how many, or a negative value. */
	int (*palette)(struct SciFile *f, const SciVar *v, unsigned char rgb[256][3]);
	void (*close)(struct SciFile *f);
} SciFile;

int sci_nc3_open(SciFile *f);
int sci_hdf5_open(SciFile *f);

/* ---- sci_select.c and sci_picture.c ---- */

uint64_t sci_var_total(const SciVar *v); /* how many values, 0 when that does not fit */
int sci_is_picture(const SciVar *v);
SciVar *sci_choose_var(SciFile *f);
/* One value in how many is kept for a side of 4096 at most, and how many that
 * leaves. */
uint64_t sci_step(uint64_t a, uint64_t b);
unsigned int sci_kept(uint64_t n, uint64_t step);
int sci_draw_picture(SciFile *f, const SciVar *v, SciPicture *pic);
void sci_close(SciFile *f);

/* A new variable, or NULL without memory or past SCI_MAX_VARS. */
SciVar *sci_add_var(SciFile *f);
SciAttr sci_attr_id(const char *name, size_t len);
void sci_attr_numbers(SciVar *v, SciAttr id, SciClass cls, const double *val, int count);
/* text is not terminated by a zero. */
void sci_attr_text(SciVar *v, SciAttr id, const char *text, size_t len);

typedef struct
{
	char name[256];
	uint64_t full_rows, full_cols;
	uint64_t step;
	unsigned int rows, cols;
	int flip_rows, flip_cols;
	int is_image;
	double *values; /* rows * cols, as stored in the file or, if !raw, unpacked and NaN when missing */
} SciGrid;

int sci_read_grid(SciFile *f, const SciVar *v, int raw, SciGrid *g);

/* what the comparisons use */
int scigrid_read(const unsigned char *data, size_t size, int raw, SciGrid *g, char *info);

#endif
