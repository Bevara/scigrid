/*
 *  The choice of the variable, the missing values and the picture. The files
 *  are read by sci_nc3.c and sci_hdf5.c.
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scigrid.h"
#include "viridis.h"

/* No fused operations: the same values on every machine. */
#pragma STDC FP_CONTRACT OFF

/* The colour of what is missing. */
#define MISSING_GREY 128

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

static void close_file(SciFile *f)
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
		text += len + strspn(text + len, " \t\r\n,");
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
static uint64_t var_total(const SciVar *v)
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
static int is_picture(const SciVar *v)
{
	if (v->is_image)
		return 1;
	return v->cls == SCI_UINT && v->size == 1 && v->uns >= 0 && v->ndims >= 3 && v->dims[v->ndims - 1] == 3 && v->dims[v->ndims - 2] > 1 && v->dims[v->ndims - 3] > 1;
}

/* The largest picture; else the largest variable whose last two dimensions are
 * longer than one; else the largest. The first one in the file wins a draw. */
static SciVar *choose_var(SciFile *f)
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
		total = var_total(v);
		if (!total)
			continue;
		rank = is_picture(v) ? 3 : v->dims[v->ndims - 1] > 1 && v->dims[v->ndims - 2] > 1 ? 2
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
		if (u->cls != SCI_OTHER && u->ndims >= 2 && u->dims[u->ndims - 1] == v->dims[v->ndims - 1] && u->dims[u->ndims - 2] == v->dims[v->ndims - 2] && var_total(u) && (from_last ? is_latitude(u) : is_longitude(u)))
			return direction(f, u, n, from_last);
	}
	return 0;
}

/* ---- the range of the colours ---- */

static uint64_t order_key(double x)
{
	uint64_t b;
	memcpy(&b, &x, 8);
	return b >> 63 ? ~b : b | 1ull << 63;
}

/* The k-th smallest of the values that are not NaN, sixteen bits at a time:
 * exact, and in constant memory. */
static double kth(const double *val, size_t n, size_t k, uint32_t *hist)
{
	uint64_t prefix = 0, key;
	double x;
	int shift;
	for (shift = 48; shift >= 0; shift -= 16)
	{
		size_t i;
		uint32_t b;
		memset(hist, 0, 65536 * sizeof(*hist));
		for (i = 0; i < n; i++)
		{
			if (isnan(val[i]))
				continue;
			key = order_key(val[i]);
			if (shift == 48 || key >> (shift + 16) == prefix)
				hist[key >> shift & 0xFFFF]++;
		}
		for (b = 0; b < 65535 && k >= hist[b]; b++)
			k -= hist[b];
		prefix = prefix << 16 | b;
	}
	key = prefix >> 63 ? prefix & ~(1ull << 63) : ~prefix;
	memcpy(&x, &key, 8);
	return x;
}

/* The percentile p, interpolated between the two values around it. */
static double percentile(const double *val, size_t n, size_t finite, double p, uint32_t *hist)
{
	double pos = (double)(finite - 1) * p, a, b, t;
	size_t k = (size_t)pos;
	t = pos - (double)k;
	a = kth(val, n, k, hist);
	if (t <= 0 || k + 1 >= finite)
		return a;
	b = kth(val, n, k + 1, hist);
	return a * (1 - t) + b * t;
}

/* 2 to 98 %; the whole range when that is a single value. */
static int colour_range(const double *val, size_t n, double *lo, double *hi)
{
	size_t i, finite = 0;
	double mn = INFINITY, mx = -INFINITY;
	uint32_t *hist;
	*lo = *hi = 0;
	for (i = 0; i < n; i++)
		if (!isnan(val[i]))
		{
			finite++;
			if (val[i] < mn)
				mn = val[i];
			if (val[i] > mx)
				mx = val[i];
		}
	if (!finite)
		return SCI_OK;
	hist = (uint32_t *)malloc(65536 * sizeof(*hist));
	if (!hist)
		return SCI_ERR_MEMORY;
	*lo = percentile(val, n, finite, 0.02, hist);
	*hi = percentile(val, n, finite, 0.98, hist);
	free(hist);
	if (!(*lo < *hi))
	{
		*lo = mn;
		*hi = mx;
	}
	return SCI_OK;
}

/* ---- drawing ---- */

static uint64_t step_for(uint64_t a, uint64_t b)
{
	uint64_t m = a > b ? a : b;
	return m / SCI_MAX_SIDE + (m % SCI_MAX_SIDE ? 1 : 0);
}

static unsigned int kept(uint64_t n, uint64_t step)
{
	return (unsigned int)((n - 1) / step + 1);
}

static int draw_grid(const SciGrid *g, SciPicture *pic)
{
	unsigned int side = g->rows > g->cols ? g->rows : g->cols;
	unsigned int zoom = side < SCI_MIN_SIDE ? (SCI_MIN_SIDE + side - 1) / side : 1, r, c, k;
	size_t stride = (size_t)g->cols * zoom * 3;
	double lo, hi;
	int e = colour_range(g->values, (size_t)g->rows * g->cols, &lo, &hi);
	if (e != SCI_OK)
		return e;
	pic->width = g->cols * zoom;
	pic->height = g->rows * zoom;
	pic->rgb = (unsigned char *)malloc(stride * pic->height);
	if (!pic->rgb)
		return SCI_ERR_MEMORY;
	for (r = 0; r < g->rows; r++)
	{
		const double *src = g->values + (size_t)(g->flip_rows ? g->rows - 1 - r : r) * g->cols;
		unsigned char *line = pic->rgb + stride * r * zoom, *dst = line;
		for (c = 0; c < g->cols; c++)
		{
			double x = src[g->flip_cols ? g->cols - 1 - c : c];
			unsigned char grey[3] = {MISSING_GREY, MISSING_GREY, MISSING_GREY};
			const unsigned char *rgb = grey;
			if (!isnan(x))
			{
				double t = 0.5;
				if (lo < hi)
					t = isfinite(hi - lo) ? (x - lo) / (hi - lo) : (x / 2 - lo / 2) / (hi / 2 - lo / 2);
				t *= 256;
				rgb = viridis[!(t > 0) ? 0 : t >= 255 ? 255
													  : (int)t];
			}
			for (k = 0; k < zoom; k++, dst += 3)
				memcpy(dst, rgb, 3);
		}
		for (k = 1; k < zoom; k++)
			memcpy(line + stride * k, line, stride);
	}
	return SCI_OK;
}

static unsigned char to_byte(double x)
{
	return !(x > 0) ? 0 : x >= 255 ? 255
								   : (unsigned char)(x + 0.5);
}

/* A picture as such, at its own size: grey, with a palette, or three colours. */
static int draw_picture(SciFile *f, const SciVar *v, SciPicture *pic)
{
	int nd = v->ndims, ay = nd - 2, ax = nd - 1, ac = -1, i, e, colours = -1, k;
	uint64_t start[SCI_MAX_DIMS] = {0}, step[SCI_MAX_DIMS], count[SCI_MAX_DIMS], s;
	unsigned char pal[256][3];
	double *buf, lo = 0, hi = 255;
	unsigned int w, h, r, c, block, n;
	size_t line, cs, xs;

	if (nd >= 3 && (!v->is_image || v->subclass == 'T' || !v->subclass))
	{
		int mode = v->interlace;
		if (!v->is_image || !mode)
			mode = v->dims[nd - 1] == 3 ? 'P' : v->dims[nd - 3] == 3 ? 'C'
											: v->dims[nd - 2] == 3	 ? 'L'
																	 : 0;
		if (mode)
		{
			ac = mode == 'P' ? nd - 1 : mode == 'L' ? nd - 2
													: nd - 3;
			ay = mode == 'C' ? nd - 2 : nd - 3;
			ax = mode == 'P' ? nd - 2 : nd - 1;
			if (v->dims[ac] != 3 || v->cls != SCI_UINT || v->size > 2)
			{
				snprintf(pic->info, sizeof(pic->info), "%.200s: colours that are not bytes", v->name);
				return SCI_ERR_VARIANT;
			}
			if (v->size == 2)
				hi = 65535;
		}
	}
	if (ac < 0 && v->subclass != 'G' && v->has_palette && v->cls != SCI_FLOAT && f->palette)
	{
		memset(pal, 0, sizeof(pal));
		colours = f->palette(f, v, pal);
	}

	s = step_for(v->dims[ax], v->dims[ay]);
	for (i = 0; i < nd; i++)
		step[i] = count[i] = 1;
	step[ax] = step[ay] = s;
	w = kept(v->dims[ax], s);
	h = kept(v->dims[ay], s);
	count[ax] = w;
	if (ac >= 0)
		count[ac] = 3;
	line = (size_t)w * (ac >= 0 ? 3 : 1);
	cs = ac == nd - 1 ? 1 : w; /* from one colour to the next, pixel and line */
	xs = ac == nd - 1 ? 3 : 1;
	if (ac < 0)
		block = h; /* its lowest and highest values may be needed */
	else
	{
		block = (unsigned int)((1 << 22) / line);
		block = block < 1 ? 1 : block > h ? h
										  : block;
	}

	pic->rgb = (unsigned char *)malloc((size_t)w * h * 3);
	buf = (double *)malloc(line * block * sizeof(double));
	if (!pic->rgb || !buf)
	{
		free(buf);
		return SCI_ERR_MEMORY;
	}
	pic->width = w;
	pic->height = h;
	for (r = 0; r < h; r += n)
	{
		n = h - r < block ? h - r : block;
		start[ay] = r * s;
		count[ay] = n;
		e = f->read(f, v, start, step, count, buf);
		if (e != SCI_OK)
		{
			free(buf);
			return e;
		}
		if (ac == nd - 3)
			cs = (size_t)w * n;
		if (ac < 0 && colours <= 0 && (v->cls != SCI_UINT || v->size != 1 || v->subclass == 'B'))
		{
			size_t j;
			lo = INFINITY;
			hi = -INFINITY;
			for (j = 0; j < line * n; j++)
				if (isfinite(buf[j]))
				{
					lo = buf[j] < lo ? buf[j] : lo;
					hi = buf[j] > hi ? buf[j] : hi;
				}
			if (v->subclass == 'B')
			{
				lo = 0;
				hi = hi > 0 ? hi : 1;
			}
			else if (v->has_range)
			{
				lo = v->range[0];
				hi = v->range[1];
			}
			if (!(lo < hi))
				hi = lo + 1;
		}
		for (k = 0; k < (int)n; k++)
		{
			unsigned int y = r + (unsigned int)k;
			unsigned char *dst = pic->rgb + (size_t)(v->origin & 2 ? h - 1 - y : y) * w * 3;
			const double *src = buf + (ac == nd - 3 ? (size_t)w : line) * (size_t)k;
			for (c = 0; c < w; c++)
			{
				unsigned char *p = dst + (size_t)(v->origin & 1 ? w - 1 - c : c) * 3;
				if (ac >= 0)
				{
					for (i = 0; i < 3; i++)
						p[i] = to_byte(src[c * xs + cs * (size_t)i] * 255 / hi);
				}
				else if (colours > 0)
				{
					double x = src[c];
					if (x >= 0 && x < colours)
						memcpy(p, pal[(int)x], 3);
					else
						memset(p, 0, 3);
				}
				else
				{
					unsigned char g = to_byte((src[c] / 2 - lo / 2) / (hi / 2 - lo / 2) * 255);
					memset(p, v->white_is_zero ? 255 - g : g, 3);
				}
			}
		}
	}
	free(buf);
	return SCI_OK;
}

/* ---- the whole file ---- */

static int open_file(SciFile *f, const unsigned char *data, size_t size, char *info)
{
	size_t at;
	memset(f, 0, sizeof(*f));
	f->data = data;
	f->size = size;
	f->info = info;
	if (size >= 4 && !memcmp(data, "CDF", 3) && (data[3] == 1 || data[3] == 2 || data[3] == 5))
		return sci_nc3_open(f);
	/* HDF5 lets something else come first, over 512 bytes and their doubles */
	for (at = 0; size >= 8 && at <= size - 8; at = at ? at * 2 : 512)
		if (!memcmp(data + at, "\211HDF\r\n\032\n", 8))
			return sci_hdf5_open(f);
	if (size >= 4 && !memcmp(data, "\016\003\023\001", 4))
		snprintf(info, 256, "HDF4 is not read");
	else if (size >= 4 && (!memcmp(data, "\315\363\0\1", 4) || !memcmp(data, "\315\363\0\2", 4) || !memcmp(data, "\0\0\377\377", 4)))
		snprintf(info, 256, "the CDF of NASA is not read");
	else
		snprintf(info, 256, "neither NetCDF nor HDF5");
	return SCI_ERR_VARIANT;
}

static int read_grid(SciFile *f, const SciVar *v, int raw, SciGrid *g)
{
	uint64_t start[SCI_MAX_DIMS] = {0}, step[SCI_MAX_DIMS], count[SCI_MAX_DIMS];
	int i, e, nd = v->ndims;

	memset(g, 0, sizeof(*g));
	snprintf(g->name, sizeof(g->name), "%s", v->name);
	g->full_rows = v->dims[nd - 2];
	g->full_cols = v->dims[nd - 1];
	g->step = step_for(g->full_rows, g->full_cols);
	g->rows = kept(g->full_rows, g->step);
	g->cols = kept(g->full_cols, g->step);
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

int scigrid_read(const unsigned char *data, size_t size, int raw, SciGrid *g, char *info)
{
	SciFile f;
	const SciVar *v;
	int e;
	info[0] = 0;
	memset(g, 0, sizeof(*g));
	e = open_file(&f, data, size, info);
	if (e == SCI_OK)
	{
		v = choose_var(&f);
		e = v ? f.check(&f, v, var_total(v)) : SCI_ERR_EMPTY;
		if (e == SCI_OK)
			e = read_grid(&f, v, raw, g);
		if (v)
			g->is_image = is_picture(v);
	}
	close_file(&f);
	return e;
}

int scigrid_draw(const unsigned char *data, size_t size, SciPicture *pic)
{
	SciFile f;
	const SciVar *v;
	SciGrid g;
	int e;
	memset(pic, 0, sizeof(*pic));
	e = open_file(&f, data, size, pic->info);
	if (e == SCI_OK)
	{
		v = choose_var(&f);
		if (!v)
		{
			snprintf(pic->info, sizeof(pic->info), "no array of numbers with two dimensions");
			e = SCI_ERR_EMPTY;
		}
		else if ((e = f.check(&f, v, var_total(v))) != SCI_OK)
			;
		else if (is_picture(v))
			e = draw_picture(&f, v, pic);
		else
		{
			e = read_grid(&f, v, 0, &g);
			if (e == SCI_OK)
				e = draw_grid(&g, pic);
			free(g.values);
		}
		if (e == SCI_OK)
			snprintf(pic->info, sizeof(pic->info), "%s", v->name);
	}
	close_file(&f);
	if (e != SCI_OK)
	{
		if (!pic->info[0])
			snprintf(pic->info, sizeof(pic->info), "damaged or cut header");
		free(pic->rgb);
		pic->rgb = NULL;
	}
	return e;
}
