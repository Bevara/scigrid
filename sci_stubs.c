/*
 *  What the HDF5 library takes from the C library and the solvers do not
 *  export: a side module can only call what the main module offers.
 *
 *  Three kinds: small functions, written here; the clock and the floating-point
 *  environment, which do not matter to reading; files, directories, shared
 *  libraries and processes, which are never used (the file is in memory), and
 *  fail if they ever are.
 *
 *  Only in the WebAssembly module: a native build has its own.
 */
#ifdef __EMSCRIPTEN__

#include <ctype.h>
#include <dirent.h>
#include <dlfcn.h>
#include <errno.h>
#include <fenv.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <time.h>
#include <unistd.h>

/* ---- small functions ---- */

size_t strnlen(const char *s, size_t n)
{
	size_t i = 0;
	while (i < n && s[i])
		i++;
	return i;
}

char *strndup(const char *s, size_t n)
{
	size_t len = strnlen(s, n);
	char *d = (char *)malloc(len + 1);
	if (d)
	{
		memcpy(d, s, len);
		d[len] = 0;
	}
	return d;
}

static int one_of(char c, const char *set)
{
	while (*set)
		if (*set++ == c)
			return 1;
	return 0;
}

size_t strspn(const char *s, const char *set)
{
	size_t i = 0;
	while (s[i] && one_of(s[i], set))
		i++;
	return i;
}

size_t strcspn(const char *s, const char *set)
{
	size_t i = 0;
	while (s[i] && !one_of(s[i], set))
		i++;
	return i;
}

char *strtok(char *s, const char *sep)
{
	static char *next;
	if (!s)
		s = next;
	if (!s)
		return NULL;
	s += strspn(s, sep);
	if (!*s)
		return next = NULL;
	next = s + strcspn(s, sep);
	if (*next)
		*next++ = 0;
	else
		next = NULL;
	return s;
}

static unsigned long long parse(const char *s, char **end, int base, int *neg, int *over)
{
	const char *p = s, *start;
	unsigned long long v = 0;
	*neg = *over = 0;
	while (isspace((unsigned char)*p))
		p++;
	if (*p == '-' || *p == '+')
		*neg = *p++ == '-';
	if ((base == 0 || base == 16) && p[0] == '0' && (p[1] | 32) == 'x' && isxdigit((unsigned char)p[2]))
	{
		p += 2;
		base = 16;
	}
	else if (base == 0)
		base = *p == '0' ? 8 : 10;
	for (start = p;; p++)
	{
		int d = *p >= '0' && *p <= '9' ? *p - '0' : (*p | 32) >= 'a' && (*p | 32) <= 'z' ? (*p | 32) - 'a' + 10
																						 : 99;
		if (d >= base)
			break;
		if (v > (ULLONG_MAX - (unsigned)d) / (unsigned)base)
			*over = 1;
		v = v * (unsigned)base + (unsigned)d;
	}
	if (end)
		*end = (char *)(p == start ? s : p);
	return v;
}

unsigned long long strtoull(const char *s, char **end, int base)
{
	int neg, over;
	unsigned long long v = parse(s, end, base, &neg, &over);
	return over ? ULLONG_MAX : neg ? 0 - v
								   : v;
}

long long strtoll(const char *s, char **end, int base)
{
	int neg, over;
	unsigned long long v = parse(s, end, base, &neg, &over);
	if (neg)
		return over || v > (unsigned long long)LLONG_MAX ? LLONG_MIN : -(long long)v;
	return over || v > (unsigned long long)LLONG_MAX ? LLONG_MAX : (long long)v;
}

unsigned long strtoul(const char *s, char **end, int base)
{
	int neg, over;
	unsigned long long v = parse(s, end, base, &neg, &over);
	return over || v > ULONG_MAX ? ULONG_MAX : neg ? 0 - (unsigned long)v
												   : (unsigned long)v;
}

long long llround(double x)
{
	double t = __builtin_trunc(x);
	if (__builtin_fabs(x - t) >= 0.5)
		t += x < 0 ? -1 : 1;
	return (long long)t;
}

int vasprintf(char **out, const char *format, va_list args)
{
	va_list again;
	int n;
	va_copy(again, args);
	n = vsnprintf(NULL, 0, format, again);
	va_end(again);
	*out = n < 0 ? NULL : (char *)malloc((size_t)n + 1);
	return *out ? vsnprintf(*out, (size_t)n + 1, format, args) : -1;
}

static void swap(char *a, char *b, size_t size)
{
	while (size--)
	{
		char c = *a;
		*a++ = *b;
		*b++ = c;
	}
}

/* Heap sort. */
void qsort_r(void *base, size_t n, size_t size, int (*cmp)(const void *, const void *, void *), void *arg)
{
	char *p = (char *)base;
	size_t start = n / 2, end = n;
	while (end > 1)
	{
		size_t root, child;
		if (start)
			start--;
		else
			swap(p, p + --end * size, size);
		for (root = start; (child = 2 * root + 1) < end; root = child)
		{
			if (child + 1 < end && cmp(p + child * size, p + (child + 1) * size, arg) < 0)
				child++;
			if (cmp(p + root * size, p + child * size, arg) >= 0)
				break;
			swap(p + root * size, p + child * size, size);
		}
	}
}

/* ---- without effect on what is read ---- */

int feholdexcept(fenv_t *env)
{
	(void)env;
	return 0;
}

int feupdateenv(const fenv_t *env)
{
	(void)env;
	return 0;
}

int gettimeofday(struct timeval *restrict tv, void *restrict tz)
{
	(void)tz;
	if (tv)
		tv->tv_sec = tv->tv_usec = 0;
	return 0;
}

int clock_gettime(clockid_t id, struct timespec *ts)
{
	(void)id;
	ts->tv_sec = ts->tv_nsec = 0;
	return 0;
}

int getrusage(int who, struct rusage *r)
{
	(void)who;
	memset(r, 0, sizeof(*r));
	return 0;
}

int nanosleep(const struct timespec *want, struct timespec *left)
{
	(void)want;
	(void)left;
	return 0;
}

void tzset(void)
{
}

struct tm *gmtime_r(const time_t *restrict t, struct tm *restrict tm)
{
	(void)t;
	memset(tm, 0, sizeof(*tm));
	return tm;
}

struct tm *localtime_r(const time_t *restrict t, struct tm *restrict tm)
{
	return gmtime_r(t, tm);
}

size_t strftime(char *restrict s, size_t n, const char *restrict format, const struct tm *restrict tm)
{
	(void)format;
	(void)tm;
	if (n)
		*s = 0;
	return 0;
}

char *strerror(int e)
{
	(void)e;
	return "error";
}

/* The library is told not to use it, and is closed after each file. */
int atexit(void (*f)(void))
{
	(void)f;
	return 0;
}

void exit(int code)
{
	(void)code;
	abort();
}

/* ---- files, never used ---- */

static int refuse(void)
{
	errno = ENOSYS;
	return -1;
}

int access(const char *path, int mode)
{
	(void)path;
	(void)mode;
	return refuse();
}

int lstat(const char *restrict path, struct stat *restrict st)
{
	(void)path;
	(void)st;
	return refuse();
}

int flock(int fd, int op)
{
	(void)fd;
	(void)op;
	return refuse();
}

int ftruncate(int fd, off_t size)
{
	(void)fd;
	(void)size;
	return refuse();
}

ssize_t pread(int fd, void *buf, size_t n, off_t at)
{
	(void)fd;
	(void)buf;
	(void)n;
	(void)at;
	return refuse();
}

ssize_t pwrite(int fd, const void *buf, size_t n, off_t at)
{
	(void)fd;
	(void)buf;
	(void)n;
	(void)at;
	return refuse();
}

char *getcwd(char *buf, size_t n)
{
	(void)buf;
	(void)n;
	refuse();
	return NULL;
}

char *realpath(const char *restrict path, char *restrict out)
{
	(void)path;
	(void)out;
	refuse();
	return NULL;
}

DIR *opendir(const char *path)
{
	(void)path;
	refuse();
	return NULL;
}

struct dirent *readdir(DIR *d)
{
	(void)d;
	return NULL;
}

int closedir(DIR *d)
{
	(void)d;
	return refuse();
}

FILE *fdopen(int fd, const char *mode)
{
	(void)fd;
	(void)mode;
	refuse();
	return NULL;
}

FILE *freopen(const char *restrict path, const char *restrict mode, FILE *restrict f)
{
	(void)path;
	(void)mode;
	(void)f;
	refuse();
	return NULL;
}

int feof(FILE *f)
{
	(void)f;
	return 1;
}

off_t ftello(FILE *f)
{
	(void)f;
	return refuse();
}

void rewind(FILE *f)
{
	(void)f;
}

void setbuf(FILE *restrict f, char *restrict buf)
{
	(void)f;
	(void)buf;
}

int setvbuf(FILE *restrict f, char *restrict buf, int mode, size_t n)
{
	(void)f;
	(void)buf;
	(void)mode;
	(void)n;
	return refuse();
}

void *dlopen(const char *path, int mode)
{
	(void)path;
	(void)mode;
	return NULL;
}

void *dlsym(void *restrict lib, const char *restrict name)
{
	(void)lib;
	(void)name;
	return NULL;
}

int dlclose(void *lib)
{
	(void)lib;
	return refuse();
}

char *dlerror(void)
{
	return "no shared libraries";
}

#endif
