/*
 *  The choice of the variable, its missing values and the way it is turned.
 *  The same file is in the scigrid and libhdf5 filters.
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scigrid.h"

/* No fused operations: the same values on every machine. */
#pragma STDC FP_CONTRACT OFF

/* ---- variables and attributes, filled in by the readers ---- */

SciVar *sci_add_var(SciFile *f)
{
	SciVar *v;
	if (f->nvars == f->avars)
	{
		int n = f->avars ? f->avars * 2 : 16;
		if (f->avars >= SCI_MAX_VARS)
			return NULL;
		v = (SciVar *)realloc(f->vars, (size_t)n * sizeof(SciVar));
		if (!v)
			return NULL;
		f->vars = v;
		f->avars = n;
	}
	v = &f->vars[f->nvars++];
	memset(v, 0, sizeof(SciVar));
	v->scale = 1;
	v->vmin = -INFINITY;
	v->vmax = INFINITY;
	return v;
}

static const struct
{
	const char *name;
	SciAttr id;
} attr_names[] = {
	{"scale_factor", SCI_A_SCALE},
	{"add_offset", SCI_A_OFFSET},
	{"_FillValue", SCI_A_FILL},
	{"missing_value", SCI_A_MISSING},
	{"valid_min", SCI_A_VALID_MIN},
	{"valid_max", SCI_A_VALID_MAX},
	{"valid_range", SCI_A_VALID_RANGE},
	{"_Unsigned", SCI_A_UNSIGNED},
	{"units", SCI_A_UNITS},
	{"standard_name", SCI_A_STANDARD_NAME},
	{"axis", SCI_A_AXIS},
	{"bounds", SCI_A_BOUNDS},
	{"climatology", SCI_A_BOUNDS},
	{"coordinates", SCI_A_COORDINATES},
	/* HDF-EOS5, as the Aura satellite writes it */
	{"ScaleFactor", SCI_A_SCALE},
	{"Offset", SCI_A_OFFSET},
	{"MissingValue", SCI_A_MISSING},
	{"Units", SCI_A_UNITS},
	/* the HDF5 image and palette specification */
	{"CLASS", SCI_A_CLASS},
	{"IMAGE_SUBCLASS", SCI_A_IMAGE_SUBCLASS},
	{"INTERLACE_MODE", SCI_A_INTERLACE},
	{"DISPLAY_ORIGIN", SCI_A_ORIGIN},
	{"IMAGE_WHITE_IS_ZERO", SCI_A_WHITE_IS_ZERO},
	{"IMAGE_MINMAXRANGE", SCI_A_MINMAX},
	{"PALETTE", SCI_A_PALETTE},
};

SciAttr sci_attr_id(const char *name, size_t len)
{
	size_t i;
	for (i = 0; i < sizeof(attr_names) / sizeof(attr_names[0]); i++)
		if (strlen(attr_names[i].name) == len && !memcmp(attr_names[i].name, name, len))
			return attr_names[i].id;
	return SCI_A_NONE;
}

void sci_attr_numbers(SciVar *v, SciAttr id, SciClass cls, const double *val, int count)
{
	int i, flt = cls == SCI_FLOAT;
	if (count < 1)
		return;
	switch (id)
	{
	case SCI_A_SCALE:
		if (isfinite(val[0]) && val[0] != 0)
			v->scale = val[0];
		break;
	case SCI_A_OFFSET:
		if (isfinite(val[0]))
			v->offset = val[0];
		break;
	case SCI_A_FILL:
		v->has_fill = 1;
		/* fall through */
	case SCI_A_MISSING:
		for (i = 0; i < count && v->nmissing < SCI_MAX_MISSING; i++)
			v->missing[v->nmissing++] = val[i];
		break;
	case SCI_A_VALID_RANGE:
		if (count < 2)
			break;
		v->vmin = val[0];
		v->vmax = val[1];
		v->vmin_flt = v->vmax_flt = flt;
		break;
	case SCI_A_VALID_MIN:
		v->vmin = val[0];
		v->vmin_flt = flt;
		break;
	case SCI_A_VALID_MAX:
		v->vmax = val[0];
		v->vmax_flt = flt;
		break;
	case SCI_A_WHITE_IS_ZERO:
		v->white_is_zero = val[0] != 0;
		break;
	case SCI_A_MINMAX:
		if (count >= 2 && isfinite(val[0]) && isfinite(val[1]) && val[0] < val[1])
		{
			v->range[0] = val[0];
			v->range[1] = val[1];
			v->has_range = 1;
		}
		break;
	case SCI_A_PALETTE:
		v->has_palette = 1;
		break;
	default:
		break;
	}
}

static char *copy_text(const char *text, size_t len)
{
	char *s = (char *)malloc(len + 1);
	if (s)
	{
		memcpy(s, text, len);
		s[len] = 0;
	}
	return s;
}

static int is_word(const char *text, size_t len, const char *word)
{
	size_t i;
	if (strlen(word) != len)
		return 0;
	for (i = 0; i < len; i++)
	{
		char c = text[i];
		if (c >= 'A' && c <= 'Z')
			c += 32;
		if (c != word[i])
			return 0;
	}
	return 1;
}

void sci_attr_text(SciVar *v, SciAttr id, const char *text, size_t len)
{
	char **dst = NULL;
	while (len && (!text[len - 1] || text[len - 1] == ' '))
		len--;
	switch (id)
	{
	case SCI_A_UNITS:
		dst = &v->units;
		break;
	case SCI_A_STANDARD_NAME:
		dst = &v->standard_name;
		break;
	case SCI_A_BOUNDS:
		dst = &v->bounds;
		break;
	case SCI_A_COORDINATES:
		dst = &v->coordinates;
		break;
	case SCI_A_AXIS:
		v->axis = len == 1 ? (char)(text[0] & ~32) : 0;
		break;
	case SCI_A_UNSIGNED:
		v->uns = is_word(text, len, "true") ? 1 : is_word(text, len, "false") ? -1 : 0;
		break;
	case SCI_A_CLASS:
		v->is_scale = is_word(text, len, "dimension_scale");
		v->is_palette = is_word(text, len, "palette");
		v->is_image = is_word(text, len, "image");
		break;
	case SCI_A_IMAGE_SUBCLASS:
		v->subclass = is_word(text, len, "image_grayscale") ? 'G' : is_word(text, len, "image_bitmap") ? 'B'
																: is_word(text, len, "image_truecolor") ? 'T'
																: is_word(text, len, "image_indexed")	? 'I'
																										: 0;
		break;
	case SCI_A_INTERLACE:
		v->interlace = is_word(text, len, "interlace_pixel") ? 'P' : is_word(text, len, "interlace_line") ? 'L'
																 : is_word(text, len, "interlace_plane")  ? 'C'
																										  : 0;
		break;
	case SCI_A_ORIGIN:
		if (len == 2)
			v->origin = ((text[1] & ~32) == 'R' ? 1 : 0) | ((text[0] & ~32) == 'L' ? 2 : 0);
		break;
	default:
		break;
	}
	if (dst)
	{
		free(*dst);
		*dst = copy_text(text, len);
	}
}

void sci_close(SciFile *f)
{
	int i;
	if (f->close)
		f->close(f);
	for (i = 0; i < f->nvars; i++)
	{
		free(f->vars[i].name);
		free(f->vars[i].units);
		free(f->vars[i].standard_name);
		free(f->vars[i].bounds);
		free(f->vars[i].coordinates);
	}
	free(f->vars);
	memset(f, 0, sizeof(*f));
}

/* ---- the choice of the variable ---- */

static const char *base_name(const char *path)
{
	const char *s = strrchr(path, '/');
	return s ? s + 1 : path;
}

static int among(const char *text, const char *const *words)
{
	if (!text)
		return 0;
	for (; *words; words++)
		if (is_word(text, strlen(text), *words))
			return 1;
	return 0;
}

static int is_latitude(const SciVar *v)
{
	static const char *const units[] = {"degrees_north", "degree_north", "degree_n", "degrees_n", "degreen", "degreesn", NULL};
	static const char *const std[] = {"latitude", NULL};
	static const char *const names[] = {"lat", "latitude", "nav_lat", "xlat", NULL};
	return among(v->units, units) || among(v->standard_name, std) || among(base_name(v->name), names);
}

static int is_longitude(const SciVar *v)
{
	static const char *const units[] = {"degrees_east", "degree_east", "degree_e", "degrees_e", "degreee", "degreese", NULL};
	static const char *const std[] = {"longitude", NULL};
	static const char *const names[] = {"lon", "longitude", "nav_lon", "xlong", NULL};
	return among(v->units, units) || among(v->standard_name, std) || among(base_name(v->name), names);
}

/* The coordinate of rows (from_last 1) that goes from south to north, or of
 * columns (0) that goes from west to east. */
static int is_map_axis(const SciVar *v, int from_last)
{
	static const char *const y[] = {"projection_y_coordinate", "grid_latitude", NULL};
	static const char *const x[] = {"projection_x_coordinate", "grid_longitude", NULL};
	if (from_last)
		return is_latitude(v) || v->axis == 'Y' || among(v->standard_name, y);
	return is_longitude(v) || v->axis == 'X' || among(v->standard_name, x);
}

static int by_name(const void *a, const void *b)
{
	return strcmp((*(const SciVar *const *)a)->name, (*(const SciVar *const *)b)->name);
}

static SciVar *find_var(SciVar **sorted, int n, const char *name)
{
	SciVar key, *pkey = &key, **r;
	key.name = (char *)name;
	r = (SciVar **)bsearch(&pkey, sorted, (size_t)n, sizeof(*sorted), by_name);
	return r ? *r : NULL;
}

/* Excludes the variables named in text, looked for in the group of v and in
 * those above it. */
static void exclude_named(SciVar **sorted, int n, const SciVar *v, const char *text)
{
	char path[1024];
	size_t dir = (size_t)(base_name(v->name) - v->name);
	while (text && *text)
	{
		size_t len = strcspn(text, " \t\r\n,"), up = dir;
		const char *word = text;
		for (text += len; *text && strchr(" \t\r\n,", *text); text++)
			;
		if (len && word[0] == '/')
		{
			word++;
			len--;
			up = 0;
		}
		if (!len)
			continue;
		for (;;)
		{
			SciVar *found;
			if (up + len < sizeof(path))
			{
				memcpy(path, v->name, up);
				memcpy(path + up, word, len);
				path[up + len] = 0;
				found = find_var(sorted, n, path);
				if (found && found != v)
				{
					found->excluded = 1;
					break;
				}
			}
			if (!up)
				break;
			for (up--; up && v->name[up - 1] != '/'; up--)
				;
		}
	}
}

static int is_bounds_name(const SciVar *v)
{
	static const char *const ends[] = {"_bnds", "_bnd", "_bounds"};
	const char *name = base_name(v->name);
	size_t i, n = strlen(name);
	if (v->ndims < 1 || v->dims[v->ndims - 1] > 8)
		return 0;
	for (i = 0; i < 3; i++)
	{
		size_t e = strlen(ends[i]);
		if (n > e && is_word(name + n - e, e, ends[i]))
			return 1;
	}
	return 0;
}

/* How many values, 0 when the number does not fit. */
uint64_t sci_var_total(const SciVar *v)
{
	uint64_t n = 1;
	int i;
	for (i = 0; i < v->ndims; i++)
	{
		if (!v->dims[i] || n > UINT64_MAX / 16 / v->dims[i])
			return 0;
		n *= v->dims[i];
	}
	return n;
}

/* A picture as such: of the class IMAGE of HDF5, or bytes of rows x columns x 3. */
int sci_is_picture(const SciVar *v)
{
	if (v->is_image)
		return 1;
	return v->cls == SCI_UINT && v->size == 1 && v->uns >= 0 && v->ndims >= 3 && v->dims[v->ndims - 1] == 3 && v->dims[v->ndims - 2] > 1 && v->dims[v->ndims - 3] > 1;
}

/* The largest picture; else the largest variable whose last two dimensions are
 * longer than one; else the largest. The first one in the file wins a draw. */
SciVar *sci_choose_var(SciFile *f)
{
	SciVar **sorted, *best = NULL;
	uint64_t best_total = 0;
	int i, rank, best_rank = 0;

	if (!f->nvars)
		return NULL;
	sorted = (SciVar **)malloc((size_t)f->nvars * sizeof(*sorted));
	if (!sorted)
		return NULL;
	for (i = 0; i < f->nvars; i++)
		sorted[i] = &f->vars[i];
	qsort(sorted, (size_t)f->nvars, sizeof(*sorted), by_name);
	for (i = 0; i < f->nvars; i++)
	{
		exclude_named(sorted, f->nvars, &f->vars[i], f->vars[i].bounds);
		exclude_named(sorted, f->nvars, &f->vars[i], f->vars[i].coordinates);
	}
	free(sorted);

	for (i = 0; i < f->nvars; i++)
	{
		SciVar *v = &f->vars[i];
		uint64_t total;
		if (v->excluded || v->cls == SCI_OTHER || v->ndims < 2 || v->ndims > SCI_MAX_DIMS || v->is_scale || v->is_palette)
			continue;
		if (is_latitude(v) || is_longitude(v) || is_bounds_name(v))
			continue;
		total = sci_var_total(v);
		if (!total)
			continue;
		rank = sci_is_picture(v) ? 3 : v->dims[v->ndims - 1] > 1 && v->dims[v->ndims - 2] > 1 ? 2
																						   : 1;
		if (rank > best_rank || (rank == best_rank && total > best_total))
		{
			best = v;
			best_rank = rank;
			best_total = total;
		}
	}
	return best;
}

/* ---- from what is stored to values ---- */

/* An attribute brought to the type of its variable. NaN when it cannot be. */
static double to_type(const SciVar *v, double x)
{
	double span;
	if (v->cls == SCI_FLOAT)
		return v->size == 4 ? (fabs(x) <= FLT_MAX || !isfinite(x) ? (double)(float)x : NAN) : x;
	if (!isfinite(x) || x != floor(x))
		return NAN;
	span = ldexp(1, v->size * 8);
	if (v->cls == SCI_INT)
	{
		if (x >= span / 2 && x < span)
			x -= span;
		return x >= -span / 2 && x <= span / 2 ? x : NAN;
	}
	if (x < 0 && x >= -span / 2)
		x += span;
	return x >= 0 && x <= span ? x : NAN;
}

/* _Unsigned: the sign the values really have. */
static double real_sign(const SciVar *v, double x)
{
	if (v->uns > 0 && v->cls == SCI_INT && x < 0)
		return x + ldexp(1, v->size * 8);
	if (v->uns < 0 && v->cls == SCI_UINT && x >= ldexp(1, v->size * 8 - 1))
		return x - ldexp(1, v->size * 8);
	return x;
}

/* What NetCDF leaves where nothing was written. Not for bytes, whose every
 * value may be meant. */
static int default_fill(const SciVar *v, double *fill)
{
	if (v->cls == SCI_FLOAT && (v->size == 4 || v->size == 8))
		*fill = 9.9692099683868690e+36;
	else if (v->cls == SCI_INT && v->size == 2)
		*fill = -32767;
	else if (v->cls == SCI_INT && v->size == 4)
		*fill = -2147483647;
	else if (v->cls == SCI_INT && v->size == 8)
		*fill = -9223372036854775806.0;
	else if (v->cls == SCI_UINT && v->size == 2)
		*fill = 65535;
	else if (v->cls == SCI_UINT && v->size == 4)
		*fill = 4294967295.0;
	else if (v->cls == SCI_UINT && v->size == 8)
		*fill = 18446744073709551614.0;
	else
		return 0;
	return 1;
}

static void unpack(const SciVar *v, double *val, size_t n)
{
	double miss[SCI_MAX_MISSING + 1], pmin = -INFINITY, pmax = INFINITY, umin = -INFINITY, umax = INFINITY, x;
	int nmiss = 0, k;
	size_t i;

	for (k = 0; k < v->nmissing; k++)
	{
		x = to_type(v, v->missing[k]);
		if (!isnan(x))
			miss[nmiss++] = x;
	}
	if (!v->has_fill && default_fill(v, &x))
		miss[nmiss++] = to_type(v, x);

	/* The valid range is one of stored values, unless it is given in floating
	 * point for integers. */
	if (v->cls == SCI_FLOAT || !v->vmin_flt)
	{
		x = real_sign(v, to_type(v, v->vmin));
		if (!isnan(x))
			pmin = x;
	}
	else
		umin = v->vmin;
	if (v->cls == SCI_FLOAT || !v->vmax_flt)
	{
		x = real_sign(v, to_type(v, v->vmax));
		if (!isnan(x))
			pmax = x;
	}
	else
		umax = v->vmax;

	for (i = 0; i < n; i++)
	{
		x = val[i];
		for (k = 0; k < nmiss; k++)
			if (x == miss[k])
				x = NAN;
		if (v->uns)
			x = real_sign(v, x);
		if (!(x >= pmin && x <= pmax))
			x = NAN;
		x = x * v->scale + v->offset;
		if (!isfinite(x) || x < umin || x > umax)
			x = NAN;
		val[i] = x;
	}
}

/* ---- which way is north ---- */

/* 1 when the values of the coordinate c grow along this axis of v, -1 when
 * they fall, 0 when it is not known. c has one dimension, or the last two of v. */
static int direction(SciFile *f, const SciVar *c, uint64_t n, int from_last)
{
	uint64_t start[SCI_MAX_DIMS] = {0}, step[SCI_MAX_DIMS], count[SCI_MAX_DIMS];
	double *val, last = NAN;
	int i, a = c->ndims == 1 ? 0 : c->ndims - 1 - from_last, turn = !from_last && is_longitude(c);
	long up = 0, down = 0;
	size_t k, m;

	for (i = 0; i < c->ndims; i++)
		step[i] = count[i] = 1;
	if (c->ndims > 1)
		start[c->ndims - 2 + from_last] = c->dims[c->ndims - 2 + from_last] / 2;
	step[a] = (n + SCI_MAX_SIDE - 1) / SCI_MAX_SIDE;
	count[a] = (n + step[a] - 1) / step[a];
	m = (size_t)count[a];
	val = (double *)malloc(m * sizeof(double));
	if (!val)
		return 0;
	if (f->read(f, c, start, step, count, val) == SCI_OK)
	{
		unpack(c, val, m);
		for (k = 0; k < m; k++)
		{
			double d = val[k] - last;
			if (isnan(val[k]))
				continue;
			if (turn && d > 180)
				d -= 360;
			else if (turn && d < -180)
				d += 360;
			up += d > 0;
			down += d < 0;
			last = val[k];
		}
	}
	free(val);
	return up > down ? 1 : down > up ? -1
									 : 0;
}

static int axis_direction(SciFile *f, const SciVar *v, int from_last)
{
	uint64_t n = v->dims[v->ndims - 1 - from_last];
	int i, c = f->coord(f, v, from_last);
	size_t dir = (size_t)(base_name(v->name) - v->name);

	if (c >= 0 && f->vars[c].ndims == 1 && f->vars[c].cls != SCI_OTHER && f->vars[c].dims[0] == n && is_map_axis(&f->vars[c], from_last))
		return direction(f, &f->vars[c], n, from_last);
	/* no link from the variable to its coordinates: one beside it that fits */
	if (c == -2)
		for (i = 0; i < f->nvars; i++)
		{
			const SciVar *u = &f->vars[i];
			if (u->cls != SCI_OTHER && u->ndims == 1 && u->dims[0] == n && (from_last ? is_latitude(u) : is_longitude(u)) && (size_t)(base_name(u->name) - u->name) == dir && !memcmp(u->name, v->name, dir))
				return direction(f, u, n, from_last);
		}
	/* a latitude and a longitude for each point */
	for (i = 0; i < f->nvars; i++)
	{
		const SciVar *u = &f->vars[i];
		if (u->cls != SCI_OTHER && u->ndims >= 2 && u->dims[u->ndims - 1] == v->dims[v->ndims - 1] && u->dims[u->ndims - 2] == v->dims[v->ndims - 2] && sci_var_total(u) && (from_last ? is_latitude(u) : is_longitude(u)))
			return direction(f, u, n, from_last);
	}
	return 0;
}

/* ---- what is read of it ---- */

uint64_t sci_step(uint64_t a, uint64_t b)
{
	uint64_t m = a > b ? a : b;
	return m / SCI_MAX_SIDE + (m % SCI_MAX_SIDE ? 1 : 0);
}

unsigned int sci_kept(uint64_t n, uint64_t step)
{
	return (unsigned int)((n - 1) / step + 1);
}

int sci_read_grid(SciFile *f, const SciVar *v, int raw, SciGrid *g)
{
	uint64_t start[SCI_MAX_DIMS] = {0}, step[SCI_MAX_DIMS], count[SCI_MAX_DIMS];
	int i, e, nd = v->ndims;

	memset(g, 0, sizeof(*g));
	snprintf(g->name, sizeof(g->name), "%s", v->name);
	g->full_rows = v->dims[nd - 2];
	g->full_cols = v->dims[nd - 1];
	g->step = sci_step(g->full_rows, g->full_cols);
	g->rows = sci_kept(g->full_rows, g->step);
	g->cols = sci_kept(g->full_cols, g->step);
	for (i = 0; i < nd; i++)
		step[i] = count[i] = 1;
	step[nd - 2] = step[nd - 1] = g->step;
	count[nd - 2] = g->rows;
	count[nd - 1] = g->cols;
	g->values = (double *)malloc((size_t)g->rows * g->cols * sizeof(double));
	if (!g->values)
		return SCI_ERR_MEMORY;
	e = f->read(f, v, start, step, count, g->values);
	if (e != SCI_OK)
	{
		free(g->values);
		g->values = NULL;
		return e;
	}
	if (!raw)
		unpack(v, g->values, (size_t)g->rows * g->cols);
	g->flip_rows = axis_direction(f, v, 1) > 0;
	g->flip_cols = axis_direction(f, v, 0) < 0;
	return SCI_OK;
}
