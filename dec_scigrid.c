/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / scientific array filter: NetCDF and HDF5, drawn
 *  as one picture.
 *
 *  The readers and the drawing (sci_*.c) have no GPAC dependency, see
 *  scigrid.h. The format is recognized from the first bytes of the file.
 */

#include <gpac/filters.h>
#include <gpac/constants.h>
#include <string.h>
#include <stdlib.h>

#include "scigrid.h"

typedef struct
{
	GF_FilterPid *ipid, *opid;
	Bool is_playing;
} GF_SciGridDecCtx;

/* The size is not known before the file is read; the graph is resolved before
 * that, from these. */
#define ANNOUNCED_WIDTH 1024
#define ANNOUNCED_HEIGHT 512

static void set_size(GF_FilterPid *pid, u32 width, u32 height)
{
	gf_filter_pid_set_property(pid, GF_PROP_PID_WIDTH, &PROP_UINT(width));
	gf_filter_pid_set_property(pid, GF_PROP_PID_HEIGHT, &PROP_UINT(height));
	gf_filter_pid_set_property(pid, GF_PROP_PID_STRIDE, &PROP_UINT(width * 3));
}

static GF_Err scigriddec_configure_pid(GF_Filter *filter, GF_FilterPid *pid, Bool is_remove)
{
	GF_SciGridDecCtx *ctx = (GF_SciGridDecCtx *)gf_filter_get_udta(filter);

	if (is_remove)
	{
		if (ctx->opid)
		{
			gf_filter_pid_remove(ctx->opid);
			ctx->opid = NULL;
		}
		ctx->ipid = NULL;
		return GF_OK;
	}
	if (!gf_filter_pid_check_caps(pid))
		return GF_NOT_SUPPORTED;

	ctx->ipid = pid;
	gf_filter_pid_set_framing_mode(pid, GF_TRUE);

	if (!ctx->opid)
		ctx->opid = gf_filter_pid_new(filter);

	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_VISUAL));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_CODECID, &PROP_UINT(GF_CODECID_RAW));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_PIXFMT, &PROP_UINT(GF_PIXEL_RGB));
	set_size(ctx->opid, ANNOUNCED_WIDTH, ANNOUNCED_HEIGHT);

	return GF_OK;
}

static Bool scigriddec_process_event(GF_Filter *filter, const GF_FilterEvent *evt)
{
	GF_SciGridDecCtx *ctx = (GF_SciGridDecCtx *)gf_filter_get_udta(filter);
	switch (evt->base.type)
	{
	case GF_FEVT_PLAY:
		ctx->is_playing = GF_TRUE;
		return GF_FALSE;
	case GF_FEVT_STOP:
		ctx->is_playing = GF_FALSE;
		return GF_FALSE;
	default:
		return GF_FALSE;
	}
}

static GF_Err scigriddec_process(GF_Filter *filter)
{
	GF_FilterPacket *pck, *dst_pck;
	const u8 *data;
	u8 *output;
	u32 size;
	SciPicture pic;
	int res;
	GF_SciGridDecCtx *ctx = (GF_SciGridDecCtx *)gf_filter_get_udta(filter);

	pck = gf_filter_pid_get_packet(ctx->ipid);
	if (!pck)
	{
		if (gf_filter_pid_is_eos(ctx->ipid))
		{
			gf_filter_pid_set_eos(ctx->opid);
			return GF_EOS;
		}
		return GF_OK;
	}
	data = gf_filter_pck_get_data(pck, &size);
	if (!data)
	{
		gf_filter_pid_drop_packet(ctx->ipid);
		return GF_IO_ERR;
	}

	res = scigrid_draw(data, size, &pic);
	gf_filter_pid_drop_packet(ctx->ipid);

	switch (res)
	{
	case SCI_OK:
		GF_LOG(GF_LOG_INFO, GF_LOG_CODEC, ("[SciGridDec] Drawing %s\n", pic.info));
		break;
	case SCI_ERR_MEMORY:
		return GF_OUT_OF_MEM;
	case SCI_ERR_VARIANT:
	case SCI_ERR_FILTER:
	case SCI_ERR_EMPTY:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[SciGridDec] Not supported: %s\n", pic.info));
		return GF_NOT_SUPPORTED;
	default:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[SciGridDec] Truncated or malformed file: %s\n", pic.info));
		return GF_NON_COMPLIANT_BITSTREAM;
	}

	set_size(ctx->opid, pic.width, pic.height);
	dst_pck = gf_filter_pck_new_alloc(ctx->opid, pic.width * pic.height * 3, &output);
	if (!dst_pck)
	{
		free(pic.rgb);
		return GF_OUT_OF_MEM;
	}
	memcpy(output, pic.rgb, (size_t)pic.width * pic.height * 3);
	free(pic.rgb);

	gf_filter_pck_set_cts(dst_pck, 0);
	gf_filter_pck_set_sap(dst_pck, GF_FILTER_SAP_1);
	gf_filter_pck_send(dst_pck);

	gf_filter_pid_set_eos(ctx->opid);
	return GF_EOS;
}

static void scigriddec_finalize(GF_Filter *filter)
{
}

static const GF_FilterCapability SciGridDecCaps[] =
	{
		CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, "nc|nc4|cdf|h5|hdf5|he5"),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_MIME, "application/x-netcdf|application/netcdf|application/x-netcdf4|application/x-hdf5|application/vnd.hdf.hdf5"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_VISUAL),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_CODECID, GF_CODECID_RAW),
};

GF_FilterRegister SciGridDecoderRegister = {
	.name = "scigriddec",
	GF_FS_SET_DESCRIPTION("Scientific array viewer (NetCDF, HDF5)")
		GF_FS_SET_HELP("This filter draws the largest array of a NetCDF (classic, 64-bit offset, CDF-5 and NetCDF-4) or HDF5 file as a colour map: its last two dimensions as rows and columns, the first index of the others, north up when the coordinates tell. Colours go from 2 to 98 % of the values, missing values are grey. An HDF5 file that holds a picture is shown as that picture.")
			.private_size = sizeof(GF_SciGridDecCtx),
	SETCAPS(SciGridDecCaps),
	.configure_pid = scigriddec_configure_pid,
	.process = scigriddec_process,
	.process_event = scigriddec_process_event,
	.finalize = scigriddec_finalize,
};

const GF_FilterRegister *EMSCRIPTEN_KEEPALIVE scigriddec_register(GF_FilterSession *session)
{
	return &SciGridDecoderRegister;
}

#include "filter_register.h"
__attribute__((constructor))
void register_scigriddec(void) {
    gf_filter_auto_register("scigriddec", scigriddec_register);
}
