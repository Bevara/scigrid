/*
 *  The colours of a grid, and the file as a whole.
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

/* ---- the whole file ---- */

int sci_is_hdf5(const unsigned char *data, size_t size)
{
	size_t at;
	/* HDF5 lets something else come first, over 512 bytes and their doubles */
	for (at = 0; size >= 8 && at <= size - 8; at = at ? at * 2 : 512)
		if (!memcmp(data + at, "\211HDF\r\n\032\n", 8))
			return 1;
	return 0;
}

static int open_file(SciFile *f, const unsigned char *data, size_t size, char *info)
{
	memset(f, 0, sizeof(*f));
	f->data = data;
	f->size = size;
	f->info = info;
	if (size >= 4 && !memcmp(data, "CDF", 3) && (data[3] == 1 || data[3] == 2 || data[3] == 5))
		return sci_nc3_open(f);
	if (size >= 4 && !memcmp(data, "\016\003\023\001", 4))
		snprintf(info, 256, "HDF4 is not read");
	else if (size >= 4 && (!memcmp(data, "\315\363\0\1", 4) || !memcmp(data, "\315\363\0\2", 4) || !memcmp(data, "\0\0\377\377", 4)))
		snprintf(info, 256, "the CDF of NASA is not read");
	else
		snprintf(info, 256, "neither NetCDF nor HDF5");
	return SCI_ERR_VARIANT;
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
		v = sci_choose_var(&f);
		e = v ? f.check(&f, v, sci_var_total(v)) : SCI_ERR_EMPTY;
		if (e == SCI_OK)
			e = sci_read_grid(&f, v, raw, g);
		if (v)
			g->is_image = sci_is_picture(v);
	}
	sci_close(&f);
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
		v = sci_choose_var(&f);
		if (!v)
		{
			snprintf(pic->info, sizeof(pic->info), "no array of numbers with two dimensions");
			e = SCI_ERR_EMPTY;
		}
		else if ((e = f.check(&f, v, sci_var_total(v))) != SCI_OK)
			;
		else if (sci_is_picture(v))
			e = sci_draw_picture(&f, v, pic);
		else
		{
			e = sci_read_grid(&f, v, 0, &g);
			if (e == SCI_OK)
				e = draw_grid(&g, pic);
			free(g.values);
		}
		if (e == SCI_OK)
			snprintf(pic->info, sizeof(pic->info), "%s", v->name);
	}
	sci_close(&f);
	if (e != SCI_OK)
	{
		if (!pic->info[0])
			snprintf(pic->info, sizeof(pic->info), "damaged or cut header");
		free(pic->rgb);
		pic->rgb = NULL;
	}
	return e;
}
