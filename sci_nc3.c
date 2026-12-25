/*
 *  NetCDF classic, from its published format: CDF-1, CDF-2 (64-bit offsets)
 *  and CDF-5 (64-bit sizes and more types). Everything is big-endian.
 *
 *  The counts of the header are never trusted: each entry read is checked
 *  against the end of the file, and what a value array should hold beyond that
 *  end is missing.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scigrid.h"

typedef struct
{
	const unsigned char *p, *end;
	int bad;
	int wide; /* CDF-5: counts and sizes on 64 bits */
	int far;  /* CDF-2 and 5: offsets on 64 bits */
} Reader;

typedef struct
{
	const unsigned char *name;
	size_t len;
	uint64_t size; /* 0: the record dimension */
	int var;	   /* its coordinate variable, or -1 */
} Dim;

typedef struct
{
	Dim *dims;
	uint64_t ndims, recsize;
} Nc3;

static uint64_t be(const unsigned char *p, int n)
{
	uint64_t v = 0;
	while (n--)
		v = v << 8 | *p++;
	return v;
}

static uint64_t get(Reader *r, int n)
{
	uint64_t v;
	if (r->bad || (size_t)(r->end - r->p) < (size_t)n)
	{
		r->bad = 1;
		return 0;
	}
	v = be(r->p, n);
	r->p += n;
	return v;
}

#define GET_COUNT(r) get(r, (r)->wide ? 8 : 4)

/* len bytes and what brings them to a multiple of four. */
static const unsigned char *skip(Reader *r, uint64_t len)
{
	const unsigned char *p = r->p;
	size_t left = (size_t)(r->end - r->p);
	if (r->bad || len > left)
	{
		r->bad = 1;
		return p;
	}
	len += (4 - len % 4) % 4;
	r->p += len > left ? left : (size_t)len;
	return p;
}

static int type_of(uint32_t t, SciClass *cls)
{
	static const struct
	{
		signed char size, cls;
	} types[12] = {
		{0, 0},
		{1, SCI_INT},	/* byte */
		{1, SCI_OTHER}, /* char */
		{2, SCI_INT},
		{4, SCI_INT},
		{4, SCI_FLOAT},
		{8, SCI_FLOAT},
		{1, SCI_UINT},
		{2, SCI_UINT},
		{4, SCI_UINT},
		{8, SCI_INT},
		{8, SCI_UINT},
	};
	if (t < 1 || t > 11)
		return 0;
	*cls = (SciClass)types[t].cls;
	return types[t].size;
}

static double value(const unsigned char *p, SciClass cls, int size)
{
	uint64_t b = be(p, size);
	if (cls == SCI_FLOAT)
	{
		if (size == 4)
		{
			uint32_t w = (uint32_t)b;
			float f;
			memcpy(&f, &w, 4);
			return f;
		}
		else
		{
			double d;
			memcpy(&d, &b, 8);
			return d;
		}
	}
	if (cls == SCI_INT)
		return size == 1 ? (int8_t)b : size == 2 ? (int16_t)b
								   : size == 4	 ? (int32_t)b
												 : (double)(int64_t)b;
	return (double)b;
}

/* v is NULL for the attributes of the file. */
static void read_attributes(Reader *r, SciVar *v)
{
	uint32_t tag = (uint32_t)get(r, 4);
	uint64_t n = GET_COUNT(r);
	if (tag != 0x0C && (tag || n))
		r->bad = 1;
	while (n-- && !r->bad)
	{
		uint64_t len = GET_COUNT(r), count;
		const unsigned char *name = skip(r, len), *val;
		SciClass cls;
		int size = type_of((uint32_t)get(r, 4), &cls);
		SciAttr id;
		count = GET_COUNT(r);
		if (r->bad || !size || count > (uint64_t)(r->end - r->p) / (unsigned)size)
		{
			r->bad = 1;
			return;
		}
		val = skip(r, count * (unsigned)size);
		id = v ? sci_attr_id((const char *)name, (size_t)len) : SCI_A_NONE;
		if (r->bad || id == SCI_A_NONE)
			continue;
		if (cls == SCI_OTHER)
			sci_attr_text(v, id, (const char *)val, (size_t)count);
		else
		{
			double num[SCI_MAX_MISSING];
			int i, m = count < SCI_MAX_MISSING ? (int)count : SCI_MAX_MISSING;
			for (i = 0; i < m; i++)
				num[i] = value(val + i * size, cls, size);
			sci_attr_numbers(v, id, cls, num, m);
		}
	}
}

/* read(): one dimension after the other. */
typedef struct
{
	const SciFile *f;
	const SciVar *v;
	const uint64_t *start, *step, *count;
	uint64_t stride[SCI_MAX_DIMS]; /* bytes from one index to the next */
	double *out;
	size_t found;
} Walk;

/* at + n * stride, or the size of the file if that is beyond it. */
static uint64_t offset(const Walk *w, uint64_t at, uint64_t n, uint64_t stride)
{
	uint64_t size = w->f->size;
	if (at >= size || (stride && n > (size - at) / stride))
		return size;
	return at + n * stride;
}

static void walk(Walk *w, int d, uint64_t at)
{
	uint64_t i;
	int bytes = w->v->size, last = d == w->v->ndims - 1;
	for (i = 0; i < w->count[d]; i++)
	{
		uint64_t p = offset(w, at, w->start[d] + i * w->step[d], w->stride[d]);
		if (!last)
			walk(w, d + 1, p);
		else if (p < w->f->size && w->f->size - p >= (unsigned)bytes)
		{
			*w->out++ = value(w->f->data + p, w->v->cls, bytes);
			w->found++;
		}
		else
			*w->out++ = NAN;
	}
}

static int nc3_missing(SciFile *f, const SciVar *v)
{
	snprintf(f->info, 256, "%.200s: the values are not in the file", v->name);
	return SCI_ERR_MALFORMED;
}

static int nc3_read(SciFile *f, const SciVar *v, const uint64_t *start, const uint64_t *step, const uint64_t *count, double *out)
{
	const Nc3 *nc = (const Nc3 *)f->priv;
	Walk w;
	uint64_t stride = (unsigned)v->size;
	int d;
	w.f = f;
	w.v = v;
	w.start = start;
	w.step = step;
	w.count = count;
	w.out = out;
	w.found = 0;
	for (d = v->ndims - 1; d >= 0; d--)
	{
		w.stride[d] = d == 0 && v->is_record ? nc->recsize : stride;
		/* past the file, any large number will do */
		stride = v->dims[d] && stride > UINT64_MAX / v->dims[d] ? UINT64_MAX : stride * v->dims[d];
	}
	walk(&w, 0, v->begin);
	return w.found ? SCI_OK : nc3_missing(f, v);
}

/* A file cut a little before its end is still drawn. One smaller than the
 * variable alone is not. */
static int nc3_check(SciFile *f, const SciVar *v, uint64_t total)
{
	return total > f->size / (unsigned)v->size ? nc3_missing(f, v) : SCI_OK;
}

static int nc3_coord(SciFile *f, const SciVar *v, int from_last)
{
	const Nc3 *nc = (const Nc3 *)f->priv;
	return nc->dims[v->dim_id[from_last]].var;
}

static void nc3_close(SciFile *f)
{
	Nc3 *nc = (Nc3 *)f->priv;
	if (nc)
		free(nc->dims);
	free(nc);
	f->priv = NULL;
}

int sci_nc3_open(SciFile *f)
{
	Reader r;
	Nc3 *nc;
	uint64_t numrecs, n, i, first_rec = UINT64_MAX, recsize = 0, nrecvars = 0, small = 0;
	uint32_t tag;
	int k, streaming;

	nc = (Nc3 *)calloc(1, sizeof(Nc3));
	if (!nc)
		return SCI_ERR_MEMORY;
	f->priv = nc;
	f->close = nc3_close;
	f->read = nc3_read;
	f->coord = nc3_coord;
	f->check = nc3_check;

	r.p = f->data + 4;
	r.end = f->data + f->size;
	r.bad = 0;
	r.wide = f->data[3] == 5;
	r.far = f->data[3] != 1;

	numrecs = GET_COUNT(&r);
	streaming = numrecs == (r.wide ? UINT64_MAX : 0xFFFFFFFFu);

	tag = (uint32_t)get(&r, 4);
	n = GET_COUNT(&r);
	/* a dimension takes eight bytes at least */
	if (r.bad || (tag != 0x0A && (tag || n)) || n > (uint64_t)(r.end - r.p) / 8 || n > 0x100000)
		return SCI_ERR_MALFORMED;
	nc->dims = (Dim *)calloc((size_t)n + 1, sizeof(Dim));
	if (!nc->dims)
		return SCI_ERR_MEMORY;
	nc->ndims = n;
	for (i = 0; i < n; i++)
	{
		nc->dims[i].len = (size_t)GET_COUNT(&r);
		nc->dims[i].name = skip(&r, nc->dims[i].len);
		nc->dims[i].size = GET_COUNT(&r);
		nc->dims[i].var = -1;
	}
	read_attributes(&r, NULL);

	tag = (uint32_t)get(&r, 4);
	n = GET_COUNT(&r);
	if (r.bad || (tag != 0x0B && (tag || n)))
		return SCI_ERR_MALFORMED;
	while (n--)
	{
		uint64_t len = GET_COUNT(&r), nd, d, bytes;
		const unsigned char *name = skip(&r, len);
		SciVar *v, spare;
		if (r.bad)
			return SCI_ERR_MALFORMED;
		/* Past the last variable kept, the others still count in the size of a
		 * record. */
		v = f->nvars < SCI_MAX_VARS ? sci_add_var(f) : NULL;
		if (!v && f->nvars < SCI_MAX_VARS)
			return SCI_ERR_MEMORY;
		if (!v)
		{
			v = &spare;
			memset(v, 0, sizeof(spare));
		}
		else
		{
			v->name = (char *)malloc((size_t)len + 1);
			if (!v->name)
				return SCI_ERR_MEMORY;
			memcpy(v->name, name, (size_t)len);
			v->name[len] = 0;
		}
		nd = GET_COUNT(&r);
		if (r.bad || nd > (uint64_t)(r.end - r.p) / 4)
			return SCI_ERR_MALFORMED;
		bytes = 1;
		for (d = 0; d < nd; d++)
		{
			uint64_t id = GET_COUNT(&r), size;
			if (r.bad || id >= nc->ndims)
				return SCI_ERR_MALFORMED;
			size = nc->dims[id].size;
			if (d < SCI_MAX_DIMS)
				v->dims[d] = size;
			if (d == 0 && !size)
				v->is_record = 1;
			else
				bytes = size && bytes > UINT64_MAX / 16 / size ? UINT64_MAX / 16 : bytes * size;
			v->dim_id[1] = v->dim_id[0];
			v->dim_id[0] = (uint32_t)id;
		}
		v->ndims = nd > SCI_MAX_DIMS ? 0 : (int)nd;
		read_attributes(&r, v == &spare ? NULL : v);
		v->size = type_of((uint32_t)get(&r, 4), &v->cls);
		GET_COUNT(&r); /* the size in bytes: the shape says it, and does not wrap */
		v->begin = get(&r, r.far ? 8 : 4);
		if (r.bad || !v->size)
			return SCI_ERR_MALFORMED;
		if (nd > SCI_MAX_DIMS)
			v->cls = SCI_OTHER;
		bytes = bytes > UINT64_MAX / 16 / 8 ? UINT64_MAX / 16 : bytes * (unsigned)v->size;
		if (v->is_record)
		{
			nrecvars++;
			small = bytes;
			bytes += (4 - bytes % 4) % 4;
			recsize = recsize > UINT64_MAX / 16 ? recsize : recsize + bytes;
			if (v->begin < first_rec)
				first_rec = v->begin;
		}
	}
	/* a variable alone in its records is not padded */
	nc->recsize = nrecvars == 1 ? small : recsize;
	/* no more records than the file has room for; the last one may be cut */
	n = nc->recsize && first_rec < f->size ? (f->size - first_rec - 1) / nc->recsize + 1 : 0;
	if (streaming)
		n = n ? (f->size - first_rec) / nc->recsize : 0;
	if (streaming || numrecs > n)
		numrecs = n;
	for (k = 0; k < f->nvars; k++)
	{
		SciVar *v = &f->vars[k];
		if (v->is_record)
			v->dims[0] = numrecs;
		if (v->ndims == 1 && v->cls != SCI_OTHER)
		{
			Dim *d = &nc->dims[v->dim_id[0]];
			if (d->len == strlen(v->name) && !memcmp(d->name, v->name, d->len))
				d->var = k;
		}
	}
	return SCI_OK;
}
