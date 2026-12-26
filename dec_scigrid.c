/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / scientific array filter: NetCDF classic, drawn
 *  as one picture.
 *
 *  The reader and the drawing (sci_*.c) have no GPAC dependency, see scigrid.h.
 *
 *  A .nc file may also be NetCDF-4, that is HDF5, which only its first bytes
 *  tell. It is then handed over as an .h5 file, for the filter that reads those
 *  (libhdf5); what comes back from it is NetCDF classic, and goes through a
 *  second instance of this filter.
 */

#include <gpac/filters.h>
#include <gpac/constants.h>
#include <string.h>
#include <stdlib.h>

#include "scigrid.h"

typedef struct
{
	GF_FilterPid *ipid, *opid;
	Bool is_playing, done;
} GF_SciGridDecCtx;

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

	/* the output is declared once the file is read: a picture, or a file */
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

/* Without an output pid yet, the session would wait for one. */
static GF_Err fails(GF_Filter *filter, GF_SciGridDecCtx *ctx, GF_Err e)
{
	ctx->done = GF_TRUE;
	gf_filter_setup_failure(filter, e);
	return e;
}

static GF_Err hand_over(GF_Filter *filter, GF_SciGridDecCtx *ctx, GF_FilterPacket *pck)
{
	GF_FilterPacket *dst;
	ctx->opid = gf_filter_pid_new(filter);
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_FILE));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_FILE_EXT, &PROP_STRING("h5"));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_MIME, &PROP_STRING("application/x-hdf5"));
	dst = gf_filter_pck_new_ref(ctx->opid, 0, 0, pck);
	if (!dst)
		return GF_OUT_OF_MEM;
	gf_filter_pck_set_framing(dst, GF_TRUE, GF_TRUE);
	gf_filter_pck_set_sap(dst, GF_FILTER_SAP_1);
	return gf_filter_pck_send(dst);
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

	if (ctx->done)
		return GF_EOS;
	pck = gf_filter_pid_get_packet(ctx->ipid);
	if (!pck)
	{
		if (gf_filter_pid_is_eos(ctx->ipid))
		{
			ctx->done = GF_TRUE;
			if (ctx->opid)
				gf_filter_pid_set_eos(ctx->opid);
			return GF_EOS;
		}
		return GF_OK;
	}
	data = gf_filter_pck_get_data(pck, &size);
	if (!data)
	{
		gf_filter_pid_drop_packet(ctx->ipid);
		return fails(filter, ctx, GF_IO_ERR);
	}
	if (sci_is_hdf5(data, size))
	{
		GF_Err e = hand_over(filter, ctx, pck);
		GF_LOG(GF_LOG_INFO, GF_LOG_CODEC, ("[SciGridDec] The file is HDF5 (NetCDF-4)\n"));
		gf_filter_pid_drop_packet(ctx->ipid);
		ctx->done = GF_TRUE;
		gf_filter_pid_set_eos(ctx->opid);
		return e ? e : GF_EOS;
	}

	res = scigrid_draw(data, size, &pic);
	gf_filter_pid_drop_packet(ctx->ipid);

	switch (res)
	{
	case SCI_OK:
		GF_LOG(GF_LOG_INFO, GF_LOG_CODEC, ("[SciGridDec] Drawing %s\n", pic.info));
		break;
	case SCI_ERR_MEMORY:
		return fails(filter, ctx, GF_OUT_OF_MEM);
	case SCI_ERR_VARIANT:
	case SCI_ERR_FILTER:
	case SCI_ERR_EMPTY:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[SciGridDec] Not supported: %s\n", pic.info));
		return fails(filter, ctx, GF_NOT_SUPPORTED);
	default:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[SciGridDec] Truncated or malformed file: %s\n", pic.info));
		return fails(filter, ctx, GF_NON_COMPLIANT_BITSTREAM);
	}

	ctx->done = GF_TRUE;
	ctx->opid = gf_filter_pid_new(filter);
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_VISUAL));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_CODECID, &PROP_UINT(GF_CODECID_RAW));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_PIXFMT, &PROP_UINT(GF_PIXEL_RGB));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_WIDTH, &PROP_UINT(pic.width));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_HEIGHT, &PROP_UINT(pic.height));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STRIDE, &PROP_UINT(pic.width * 3));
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
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, "nc|cdf"),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_MIME, "application/x-netcdf|application/netcdf"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_VISUAL),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_CODECID, GF_CODECID_RAW),
		{0},
		CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, "nc|cdf"),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_MIME, "application/x-netcdf|application/netcdf"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
};

GF_FilterRegister SciGridDecoderRegister = {
	.name = "scigriddec",
	GF_FS_SET_DESCRIPTION("Scientific array viewer (NetCDF)")
		GF_FS_SET_HELP("This filter draws the largest array of a NetCDF file (classic, 64-bit offset and CDF-5) as a colour map: its last two dimensions as rows and columns, the first index of the others, north up when the coordinates tell. Colours go from 2 to 98 % of the values, missing values are grey. A NetCDF-4 file is handed over as HDF5, for the filter that reads it.")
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
