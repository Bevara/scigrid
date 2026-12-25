/*
 *  HDF5, and NetCDF-4 which is made of it, with the HDF5 library.
 *
 *  The file is read where it is, in memory, and nothing else is ever opened:
 *  links to other files, values kept in other files and virtual datasets are
 *  left out.
 *
 *  The library asks for memory through h5_malloc, h5_calloc and h5_realloc
 *  (it is built that way). A damaged file, or one made to harm, gives sizes in
 *  gigabytes: a request above the limit of the moment gets none. The sum of
 *  the requests is limited too, which ends the loops a damaged list makes.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <hdf5.h>

#include "scigrid.h"

#define MAX_GROUPS 4096
#define MAX_DEPTH 64
#define MAX_TEXT 65536
#define ALLOC_SUM ((uint64_t)1 << 28)

static size_t alloc_limit = (size_t)1 << 22;
static uint64_t alloc_left = ALLOC_SUM; /* bytes that may still be asked for */

static int allowed(size_t n)
{
	if (n > alloc_limit || n > alloc_left)
		return 0;
	alloc_left -= n;
	return 1;
}

void *h5_malloc(size_t n)
{
	return allowed(n) ? malloc(n) : NULL;
}

void *h5_calloc(size_t n, size_t size)
{
	return (size && n > alloc_limit / size) || !allowed(n * size) ? NULL : calloc(n, size);
}

void *h5_realloc(void *p, size_t n)
{
	return allowed(n) ? realloc(p, n) : NULL;
}

/* ---- the file image: the bytes given, never copied ---- */

static void *image_malloc(size_t size, H5FD_file_image_op_t op, void *udata)
{
	const SciFile *f = (const SciFile *)udata;
	(void)op;
	return size == f->size ? (void *)f->data : NULL;
}

static void *image_memcpy(void *dst, const void *src, size_t size, H5FD_file_image_op_t op, void *udata)
{
	const SciFile *f = (const SciFile *)udata;
	(void)op;
	return dst == src && dst == (const void *)f->data && size == f->size ? dst : NULL;
}

static void *image_realloc(void *p, size_t size, H5FD_file_image_op_t op, void *udata)
{
	(void)p;
	(void)size;
	(void)op;
	(void)udata;
	return NULL; /* the file is not written to */
}

static herr_t image_free(void *p, H5FD_file_image_op_t op, void *udata)
{
	(void)p;
	(void)op;
	(void)udata;
	return 0;
}

static void *udata_copy(void *udata)
{
	return udata;
}

static herr_t udata_free(void *udata)
{
	(void)udata;
	return 0;
}

static hid_t open_image(SciFile *f)
{
	H5FD_file_image_callbacks_t cb = {image_malloc, image_memcpy, image_realloc, image_free, udata_copy, udata_free, NULL};
	hid_t fapl = H5Pcreate(H5P_FILE_ACCESS), file = H5I_INVALID_HID;
	cb.udata = f;
	if (fapl >= 0 && H5Pset_fapl_core(fapl, 65536, 0) >= 0 && H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG) >= 0 && H5Pset_file_image_callbacks(fapl, &cb) >= 0 && H5Pset_file_image(fapl, (void *)f->data, f->size) >= 0)
		file = H5Fopen("memory", H5F_ACC_RDONLY, fapl);
	if (fapl >= 0)
		H5Pclose(fapl);
	return file;
}

/* ---- attributes ---- */

static void read_text(SciVar *v, SciAttr id, hid_t attr, hid_t type)
{
	hid_t space;
	if (H5Tis_variable_str(type) > 0)
	{
		char *s = NULL;
		if (H5Aread(attr, type, &s) >= 0 && s)
			sci_attr_text(v, id, s, strnlen(s, MAX_TEXT));
		if (s && (space = H5Aget_space(attr)) >= 0)
		{
			H5Treclaim(type, space, H5P_DEFAULT, &s);
			H5Sclose(space);
		}
	}
	else
	{
		size_t n = H5Tget_size(type);
		char *s = n && n <= MAX_TEXT ? (char *)malloc(n) : NULL;
		if (s && H5Aread(attr, type, s) >= 0)
			sci_attr_text(v, id, s, strnlen(s, n));
		free(s);
	}
}

static herr_t on_attribute(hid_t obj, const char *name, const H5A_info_t *info, void *udata)
{
	SciVar *v = (SciVar *)udata;
	SciAttr id = sci_attr_id(name, strlen(name));
	hid_t attr, type, space;
	hssize_t n;
	(void)info;
	if (id == SCI_A_NONE || (attr = H5Aopen(obj, name, H5P_DEFAULT)) < 0)
		return 0;
	type = H5Aget_type(attr);
	space = H5Aget_space(attr);
	n = space >= 0 ? H5Sget_simple_extent_npoints(space) : 0;
	if (type >= 0 && n >= 1)
	{
		H5T_class_t cls = H5Tget_class(type);
		double num[SCI_MAX_MISSING];
		if (cls == H5T_STRING && n == 1)
			read_text(v, id, attr, type);
		else if ((cls == H5T_INTEGER || cls == H5T_FLOAT) && n <= SCI_MAX_MISSING && H5Aread(attr, H5T_NATIVE_DOUBLE, num) >= 0)
			sci_attr_numbers(v, id, cls == H5T_FLOAT ? SCI_FLOAT : SCI_INT, num, (int)n);
		else if (cls == H5T_REFERENCE && id == SCI_A_PALETTE)
			v->has_palette = 1;
	}
	if (space >= 0)
		H5Sclose(space);
	if (type >= 0)
		H5Tclose(type);
	H5Aclose(attr);
	return 0;
}

/* ---- the datasets of the file ---- */

static int read_dataset(SciFile *f, hid_t did, const char *path, const H5O_token_t *token)
{
	SciVar *v = sci_add_var(f);
	hid_t type, space, dcpl;
	hsize_t n = 0;
	H5D_fill_value_t fill;
	if (!v)
		return f->nvars < SCI_MAX_VARS ? SCI_ERR_MEMORY : SCI_OK;
	v->name = strdup(path);
	if (!v->name)
		return SCI_ERR_MEMORY;
	memcpy(v->token, token, sizeof(v->token));

	type = H5Dget_type(did);
	space = H5Dget_space(did);
	if (type >= 0 && space >= 0 && H5Sget_simple_extent_type(space) == H5S_SIMPLE)
	{
		H5T_class_t cls = H5Tget_class(type);
		hsize_t dims[H5S_MAX_RANK];
		int i, nd = H5Sget_simple_extent_ndims(space);
		size_t size = H5Tget_size(type);
		if (nd > 0 && nd <= SCI_MAX_DIMS && size <= 16 && H5Sget_simple_extent_dims(space, dims, NULL) == nd)
		{
			v->ndims = nd;
			for (i = 0; i < nd; i++)
				v->dims[i] = dims[i];
			v->size = (int)size;
			if (cls == H5T_INTEGER)
				v->cls = H5Tget_sign(type) == H5T_SGN_NONE ? SCI_UINT : SCI_INT;
			else if (cls == H5T_FLOAT)
				v->cls = SCI_FLOAT;
		}
	}
	if (type >= 0)
		H5Tclose(type);
	if (space >= 0)
		H5Sclose(space);
	if (v->cls == SCI_OTHER)
		return SCI_OK;

	H5Aiterate2(did, H5_INDEX_NAME, H5_ITER_NATIVE, &n, on_attribute, v);

	/* The fill value of the dataset, where the attribute does not say. Zero is
	 * more often a value, and so is any byte. */
	if (!v->has_fill && v->size > 1 && (dcpl = H5Dget_create_plist(did)) >= 0)
	{
		double x;
		if (H5Pfill_value_defined(dcpl, &fill) >= 0 && fill == H5D_FILL_VALUE_USER_DEFINED && H5Pget_fill_value(dcpl, H5T_NATIVE_DOUBLE, &x) >= 0 && x != 0)
			sci_attr_numbers(v, SCI_A_FILL, SCI_FLOAT, &x, 1);
		H5Pclose(dcpl);
	}
	return SCI_OK;
}

typedef struct
{
	H5O_token_t token;
	char *path; /* with a slash at the end, but for the root */
	int depth;
} Group;

typedef struct
{
	SciFile *f;
	Group *groups;
	int ngroups, at;
	int links, err;
} Scan;

static herr_t on_link(hid_t gid, const char *name, const H5L_info2_t *info, void *udata)
{
	Scan *s = (Scan *)udata;
	const Group *g = &s->groups[s->at];
	hid_t obj;
	H5I_type_t kind;
	char *path;
	size_t a = strlen(g->path), b = strlen(name);
	/* The links to other files are not of this type. */
	if (info->type != H5L_TYPE_HARD)
		return 0;
	if (++s->links > 4 * SCI_MAX_VARS || a + b > MAX_TEXT)
		return 1;
	obj = H5Oopen_by_token(gid, info->u.token);
	if (obj < 0)
		return 0;
	path = (char *)malloc(a + b + 2);
	if (!path)
	{
		H5Oclose(obj);
		s->err = SCI_ERR_MEMORY;
		return 1;
	}
	memcpy(path, g->path, a);
	memcpy(path + a, name, b + 1);
	kind = H5Iget_type(obj);
	if (kind == H5I_DATASET)
		s->err = read_dataset(s->f, obj, path, &info->u.token);
	else if (kind == H5I_GROUP && s->ngroups < MAX_GROUPS && g->depth < MAX_DEPTH)
	{
		int i;
		/* a group may hold itself */
		for (i = 0; i < s->ngroups; i++)
			if (!memcmp(&s->groups[i].token, &info->u.token, sizeof(H5O_token_t)))
				break;
		if (i == s->ngroups)
		{
			memcpy(path + a + b, "/", 2);
			s->groups[i].token = info->u.token;
			s->groups[i].path = path;
			s->groups[i].depth = g->depth + 1;
			s->ngroups++;
			path = NULL;
		}
	}
	free(path);
	H5Oclose(obj);
	return s->err ? 1 : s->f->nvars >= SCI_MAX_VARS;
}

/* The datasets of a group before those of the groups in it, in the order they
 * were created when the file keeps it, by name otherwise. */
static int scan(SciFile *f, hid_t file)
{
	Scan s;
	H5O_info2_t root;
	memset(&s, 0, sizeof(s));
	s.f = f;
	if (H5Oget_info3(file, &root, H5O_INFO_BASIC) < 0)
		return SCI_ERR_MALFORMED;
	s.groups = (Group *)calloc(MAX_GROUPS, sizeof(Group));
	if (!s.groups)
		return SCI_ERR_MEMORY;
	s.groups[0].token = root.token;
	s.groups[0].path = (char *)calloc(1, 1);
	s.ngroups = 1;
	if (!s.groups[0].path)
		s.err = SCI_ERR_MEMORY;
	for (; s.at < s.ngroups && !s.err && f->nvars < SCI_MAX_VARS; s.at++)
	{
		hid_t gid = H5Oopen_by_token(file, s.groups[s.at].token), gcpl;
		unsigned order = 0;
		hsize_t n = 0;
		if (gid < 0)
			continue;
		gcpl = H5Gget_create_plist(gid);
		if (gcpl >= 0)
		{
			if (H5Pget_link_creation_order(gcpl, &order) < 0)
				order = 0;
			H5Pclose(gcpl);
		}
		H5Literate2(gid, order & H5P_CRT_ORDER_TRACKED ? H5_INDEX_CRT_ORDER : H5_INDEX_NAME, H5_ITER_INC, &n, on_link, &s);
		H5Oclose(gid);
	}
	for (s.at = 0; s.at < s.ngroups; s.at++)
		free(s.groups[s.at].path);
	free(s.groups);
	return s.err;
}

/* ---- values ---- */

static hid_t open_var(SciFile *f, const SciVar *v)
{
	H5O_token_t token;
	memcpy(&token, v->token, sizeof(token));
	return H5Oopen_by_token(*(hid_t *)f->priv, token);
}

static const char *filter_name(H5Z_filter_t id)
{
	switch (id)
	{
	case 305:
		return "LZO";
	case 307:
		return "bzip2";
	case 32000:
		return "LZF";
	case 32001:
		return "Blosc";
	case 32004:
		return "LZ4";
	case 32008:
		return "bitshuffle";
	case 32013:
		return "ZFP";
	case 32015:
		return "Zstandard";
	case 32026:
		return "Blosc2";
	default:
		return "unknown";
	}
}

/* What the storage of a dataset is, and what one chunk asks for. chunk[] is
 * set to the whole dataset when there are no chunks. */
static int check_storage(SciFile *f, const SciVar *v, hid_t did, uint64_t *chunk, uint64_t *chunk_bytes)
{
	hid_t dcpl = H5Dget_create_plist(did);
	H5D_layout_t layout;
	int i, n, e = SCI_OK, squeezed = 0;
	uint64_t bytes = (unsigned)v->size;
	if (dcpl < 0)
		return SCI_ERR_MALFORMED;
	*chunk_bytes = 0;
	for (i = 0; i < v->ndims; i++)
		chunk[i] = v->dims[i];
	layout = H5Pget_layout(dcpl);
	if (layout == H5D_VIRTUAL || H5Pget_external_count(dcpl) > 0)
	{
		snprintf(f->info, 256, "%.200s: values in other files", v->name);
		e = SCI_ERR_VARIANT;
	}
	else if (layout == H5D_CHUNKED)
	{
		hsize_t c[H5S_MAX_RANK];
		n = H5Pget_nfilters(dcpl);
		for (i = 0; i < n && !e; i++)
		{
			unsigned flags, config;
			size_t ncd = 0;
			H5Z_filter_t id = H5Pget_filter2(dcpl, (unsigned)i, &flags, &ncd, NULL, 0, NULL, &config);
			if (id < 0 || id > H5Z_FILTER_RESERVED || H5Zfilter_avail(id) <= 0)
			{
				snprintf(f->info, 256, "%.150s: compression filter %d (%s) is not read", v->name, (int)id, filter_name(id));
				e = SCI_ERR_FILTER;
			}
			squeezed |= id != H5Z_FILTER_SHUFFLE && id != H5Z_FILTER_FLETCHER32;
		}
		if (!e && H5Pget_chunk(dcpl, H5S_MAX_RANK, c) != v->ndims)
			e = SCI_ERR_MALFORMED;
		for (i = 0; i < v->ndims && !e; i++)
		{
			if (!c[i] || bytes > UINT32_MAX / c[i])
				e = SCI_ERR_MALFORMED;
			else
				bytes *= c[i];
			chunk[i] = c[i];
		}
		/* A chunk is held whole in memory: 64 MB at least are allowed, beyond
		 * that what the file could hold, deflate making a thousand bytes of
		 * one at the very most. */
		if (!e && bytes > (1u << 26) && (bytes > (1u << 30) || bytes / (squeezed ? 1032 : 1) > f->size))
		{
			snprintf(f->info, 256, "%.150s: chunks of %.0f bytes", v->name, (double)bytes);
			e = SCI_ERR_MALFORMED;
		}
		*chunk_bytes = bytes;
	}
	else if (layout != H5D_CONTIGUOUS && layout != H5D_COMPACT)
		e = SCI_ERR_VARIANT;
	H5Pclose(dcpl);
	return e;
}

static int h5_check(SciFile *f, const SciVar *v, uint64_t total)
{
	uint64_t chunk[SCI_MAX_DIMS], chunk_bytes;
	hid_t did = open_var(f, v);
	int e;
	if (did < 0)
		return SCI_ERR_MALFORMED;
	e = check_storage(f, v, did, chunk, &chunk_bytes);
	if (!e)
	{
		uint64_t stored = H5Dget_storage_size(did);
		if (!stored)
		{
			snprintf(f->info, 256, "%.200s: nothing was ever written in it", v->name);
			e = SCI_ERR_EMPTY;
		}
		/* Chunks shrink, a thousand times at most with deflate, and may not be
		 * there at all; so there is some room, but no more. */
		else if (total / 4096 * (unsigned)v->size > f->size || (!chunk_bytes && total > f->size / (unsigned)v->size))
		{
			snprintf(f->info, 256, "%.200s: more values than the file can hold", v->name);
			e = SCI_ERR_MALFORMED;
		}
	}
	H5Dclose(did);
	return e;
}

/* The type of the values in memory: that of the file, in the order of this
 * machine. to_double() makes doubles of them, in place. */
static hid_t memory_type(const SciVar *v)
{
	switch (v->cls == SCI_OTHER ? 0 : v->size * 10 + v->cls)
	{
	case 10 + SCI_INT:
		return H5T_NATIVE_INT8;
	case 20 + SCI_INT:
		return H5T_NATIVE_INT16;
	case 40 + SCI_INT:
		return H5T_NATIVE_INT32;
	case 80 + SCI_INT:
		return H5T_NATIVE_INT64;
	case 10 + SCI_UINT:
		return H5T_NATIVE_UINT8;
	case 20 + SCI_UINT:
		return H5T_NATIVE_UINT16;
	case 40 + SCI_UINT:
		return H5T_NATIVE_UINT32;
	case 80 + SCI_UINT:
		return H5T_NATIVE_UINT64;
	case 40 + SCI_FLOAT:
		return H5T_NATIVE_FLOAT;
	default:
		return H5T_NATIVE_DOUBLE;
	}
}

/* From the last value to the first: a double never is the shorter. */
#define SPREAD(type)                            \
	while (n--)                                 \
	{                                           \
		type x;                                 \
		memcpy(&x, p + n * sizeof(x), sizeof(x)); \
		out[n] = (double)x;                     \
	}                                           \
	break

static void to_double(const SciVar *v, double *out, size_t n)
{
	const char *p = (const char *)out;
	switch (v->size * 10 + v->cls)
	{
	case 10 + SCI_INT:
		SPREAD(int8_t);
	case 20 + SCI_INT:
		SPREAD(int16_t);
	case 40 + SCI_INT:
		SPREAD(int32_t);
	case 80 + SCI_INT:
		SPREAD(int64_t);
	case 10 + SCI_UINT:
		SPREAD(uint8_t);
	case 20 + SCI_UINT:
		SPREAD(uint16_t);
	case 40 + SCI_UINT:
		SPREAD(uint32_t);
	case 80 + SCI_UINT:
		SPREAD(uint64_t);
	case 40 + SCI_FLOAT:
		SPREAD(float);
	default:
		break;
	}
}

/* How many chunks are touched along a dimension. */
static uint64_t touched(uint64_t step, uint64_t count, uint64_t chunk)
{
	return step >= chunk ? count : (step * (count - 1)) / chunk + 2;
}

#define CHUNKS_AT_ONCE 16384

static int h5_read(SciFile *f, const SciVar *v, const uint64_t *start, const uint64_t *step, const uint64_t *count, double *out)
{
	hid_t did = open_var(f, v), space = H5I_INVALID_HID, mem = H5I_INVALID_HID;
	uint64_t chunk[SCI_MAX_DIMS], chunk_bytes = 0, chunks = 1, rows, done, line = 1;
	size_t old_limit = alloc_limit;
	uint64_t old_left = alloc_left;
	int i, e, nd = v->ndims, by = 0;
	if (did < 0)
		return SCI_ERR_MALFORMED;
	e = check_storage(f, v, did, chunk, &chunk_bytes);
	if (e)
	{
		H5Dclose(did);
		return e;
	}
	/* The library keeps a record for each chunk of a request: read by blocks
	 * of the first dimension that has more than one value. */
	while (by < nd - 1 && count[by] == 1)
		by++;
	rows = count[by];
	for (i = by; i < nd; i++)
	{
		if (i > by)
			line *= count[i];
		if (chunk_bytes && i > by)
			chunks *= touched(step[i], count[i], chunk[i]);
	}
	if (chunk_bytes)
	{
		uint64_t all = chunks * touched(step[by], count[by], chunk[by]);
		/* an entry in the index of chunks takes eight bytes at least */
		if (all > 65536 && all > f->size / 8)
		{
			snprintf(f->info, 256, "%.150s: more chunks than the file can hold", v->name);
			H5Dclose(did);
			return SCI_ERR_MALFORMED;
		}
		if (all > CHUNKS_AT_ONCE)
		{
			uint64_t in_chunk = step[by] >= chunk[by] ? 1 : chunk[by] / step[by];
			rows = chunks >= CHUNKS_AT_ONCE ? in_chunk : in_chunk * (CHUNKS_AT_ONCE / chunks);
			if (rows > count[by])
				rows = count[by];
		}
		alloc_limit = (size_t)1 << 22;
		if (alloc_limit < 2 * chunk_bytes + 65536)
			alloc_limit = (size_t)(2 * chunk_bytes + 65536);
	}
	space = H5Dget_space(did);
	for (done = 0; done < count[by] && !e; done += rows)
	{
		hsize_t from[SCI_MAX_DIMS], every[SCI_MAX_DIMS], n[SCI_MAX_DIMS], total;
		for (i = 0; i < nd; i++)
		{
			from[i] = start[i];
			every[i] = step[i];
			n[i] = count[i];
		}
		from[by] += done * step[by];
		if (n[by] > count[by] - done)
			n[by] = count[by] - done;
		if (n[by] > rows)
			n[by] = rows;
		total = n[by] * line;
		/* each filter of a chunk asks for a buffer or two */
		alloc_left = ALLOC_SUM + 4 * (uint64_t)f->size;
		if (chunk_bytes)
			alloc_left += 16 * chunk_bytes * chunks * touched(step[by], n[by], chunk[by]);
		mem = H5Screate_simple(1, &total, NULL);
		if (space < 0 || mem < 0 || H5Sselect_hyperslab(space, H5S_SELECT_SET, from, every, n, NULL) < 0 || H5Dread(did, memory_type(v), mem, space, H5P_DEFAULT, out + done * line) < 0)
		{
			snprintf(f->info, 256, "%.200s: the values cannot be read", v->name);
			e = SCI_ERR_MALFORMED;
		}
		else
			to_double(v, out + done * line, (size_t)total);
		if (mem >= 0)
			H5Sclose(mem);
	}
	alloc_limit = old_limit;
	alloc_left = old_left;
	if (space >= 0)
		H5Sclose(space);
	H5Dclose(did);
	return e;
}

/* The dataset an object reference points to. */
static hid_t follow(hid_t did, const hobj_ref_t *ref)
{
	hid_t obj = H5Rdereference2(did, H5P_DEFAULT, H5R_OBJECT, ref);
	if (obj >= 0 && H5Iget_type(obj) != H5I_DATASET)
	{
		H5Oclose(obj);
		return H5I_INVALID_HID;
	}
	return obj;
}

/* DIMENSION_LIST: for each dimension, references to its scales. */
static int h5_coord(SciFile *f, const SciVar *v, int from_last)
{
	hid_t did = open_var(f, v), attr = H5I_INVALID_HID, type = H5I_INVALID_HID, mem, space = H5I_INVALID_HID, base = H5I_INVALID_HID;
	hvl_t *list = NULL;
	int i, found = -2, axis = v->ndims - 1 - from_last;
	if (did < 0)
		return -2;
	if (H5Aexists(did, "DIMENSION_LIST") > 0 && (attr = H5Aopen(did, "DIMENSION_LIST", H5P_DEFAULT)) >= 0)
	{
		type = H5Aget_type(attr);
		space = H5Aget_space(attr);
		base = type >= 0 && H5Tget_class(type) == H5T_VLEN ? H5Tget_super(type) : H5I_INVALID_HID;
		if (base >= 0 && H5Tequal(base, H5T_STD_REF_OBJ) > 0 && H5Sget_simple_extent_npoints(space) == v->ndims)
		{
			list = (hvl_t *)calloc((size_t)v->ndims, sizeof(hvl_t));
			mem = H5Tvlen_create(H5T_STD_REF_OBJ);
			if (list && mem >= 0 && H5Aread(attr, mem, list) >= 0)
			{
				hid_t scale = list[axis].len && list[axis].p ? follow(did, (const hobj_ref_t *)list[axis].p) : H5I_INVALID_HID;
				H5O_info2_t info;
				found = -1;
				if (scale >= 0)
				{
					if (H5Oget_info3(scale, &info, H5O_INFO_BASIC) >= 0)
						for (i = 0; i < f->nvars; i++)
							if (!memcmp(f->vars[i].token, &info.token, sizeof(f->vars[i].token)))
							{
								found = i;
								break;
							}
					H5Oclose(scale);
				}
				H5Treclaim(mem, space, H5P_DEFAULT, list);
			}
			if (mem >= 0)
				H5Tclose(mem);
			free(list);
		}
	}
	if (base >= 0)
		H5Tclose(base);
	if (space >= 0)
		H5Sclose(space);
	if (type >= 0)
		H5Tclose(type);
	if (attr >= 0)
		H5Aclose(attr);
	H5Dclose(did);
	return found;
}

/* The first palette of a picture: colours x 3 bytes. */
static int h5_palette(SciFile *f, const SciVar *v, unsigned char rgb[256][3])
{
	hid_t did = open_var(f, v), attr = H5I_INVALID_HID, type = H5I_INVALID_HID, space = H5I_INVALID_HID, pal = H5I_INVALID_HID;
	hobj_ref_t ref[SCI_MAX_MISSING];
	hsize_t dims[2] = {0, 0};
	int n = -1;
	hssize_t refs;
	if (did < 0)
		return -1;
	if ((attr = H5Aopen(did, "PALETTE", H5P_DEFAULT)) >= 0)
	{
		type = H5Aget_type(attr);
		space = H5Aget_space(attr);
		refs = space >= 0 ? H5Sget_simple_extent_npoints(space) : 0;
		if (type >= 0 && H5Tequal(type, H5T_STD_REF_OBJ) > 0 && refs >= 1 && refs <= SCI_MAX_MISSING && H5Aread(attr, H5T_STD_REF_OBJ, ref) >= 0)
			pal = follow(did, ref);
		if (space >= 0)
			H5Sclose(space);
		if (type >= 0)
			H5Tclose(type);
		H5Aclose(attr);
	}
	if (pal >= 0)
	{
		uint64_t chunk[SCI_MAX_DIMS], bytes;
		SciVar p;
		memset(&p, 0, sizeof(p));
		p.name = v->name;
		p.size = 1;
		p.ndims = 2;
		space = H5Dget_space(pal);
		type = H5Dget_type(pal);
		if (space >= 0 && type >= 0 && H5Tget_class(type) == H5T_INTEGER && H5Tget_size(type) == 1 && H5Sget_simple_extent_ndims(space) == 2 && H5Sget_simple_extent_dims(space, dims, NULL) == 2 && dims[0] >= 1 && dims[0] <= 256 && dims[1] == 3)
		{
			p.dims[0] = dims[0];
			p.dims[1] = dims[1];
			if (check_storage(f, &p, pal, chunk, &bytes) == SCI_OK && H5Dread(pal, H5T_NATIVE_UCHAR, H5S_ALL, H5S_ALL, H5P_DEFAULT, rgb) >= 0)
				n = (int)dims[0];
		}
		if (type >= 0)
			H5Tclose(type);
		if (space >= 0)
			H5Sclose(space);
		H5Dclose(pal);
	}
	H5Dclose(did);
	return n;
}

static void h5_done(SciFile *f)
{
	hid_t *file = (hid_t *)f->priv;
	if (file)
	{
		if (*file >= 0)
			H5Fclose(*file);
		free(file);
		H5close();
	}
	f->priv = NULL;
}

int sci_hdf5_open(SciFile *f)
{
	hid_t *file = (hid_t *)malloc(sizeof(hid_t));
	int e;
	if (!file)
		return SCI_ERR_MEMORY;
	*file = H5I_INVALID_HID;
	f->priv = file;
	f->close = h5_done;
	f->read = h5_read;
	f->coord = h5_coord;
	f->check = h5_check;
	f->palette = h5_palette;

	/* headers and lists cannot be larger than the file */
	alloc_limit = ((size_t)1 << 22) + f->size;
	alloc_left = ALLOC_SUM + 64 * (uint64_t)f->size;
	H5dont_atexit();
	if (H5open() < 0)
		return SCI_ERR_MEMORY;
	H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
	H5PLset_loading_state(0);
	*file = open_image(f);
	if (*file < 0)
	{
		snprintf(f->info, 256, "damaged or cut HDF5 file");
		return SCI_ERR_MALFORMED;
	}
	e = scan(f, *file);
	return e;
}
