/*
 *  A variable that holds a picture. The same file is in the scigrid and
 *  libhdf5 filters.
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scigrid.h"

/* No fused operations: the same values on every machine. */
#pragma STDC FP_CONTRACT OFF

static unsigned char to_byte(double x)
{
	return !(x > 0) ? 0 : x >= 255 ? 255
								   : (unsigned char)(x + 0.5);
}

/* A picture as such, at its own size: grey, with a palette, or three colours. */
int sci_draw_picture(SciFile *f, const SciVar *v, SciPicture *pic)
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

	s = sci_step(v->dims[ax], v->dims[ay]);
	for (i = 0; i < nd; i++)
		step[i] = count[i] = 1;
	step[ax] = step[ay] = s;
	w = sci_kept(v->dims[ax], s);
	h = sci_kept(v->dims[ay], s);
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
