# scigrid
This filter draws the largest array of a NetCDF classic file (64-bit offset and CDF-5 included) as a colour map. NetCDF-4 files are HDF5: it hands them over to the filter that reads those.

NetCDF classic is read by a small reader written here. HDF5 and NetCDF-4 take a
library fifty times larger, which is in a filter of its own,
[libhdf5](https://github.com/Bevara/libhdf5), loaded for those files only:

- `.nc` and `.cdf` files come here. When the first bytes are those of HDF5, the
  file goes on unchanged as `.h5`;
- `libhdf5` takes `.h5`, `.hdf5`, `.he5` and `.nc4`, applies the rules below to
  the file, and passes the array on as NetCDF classic;
- this filter draws it.

## Which array is drawn

1. A picture, when there is one: a dataset of the class `IMAGE` (the HDF5 image
   specification: grey, with a palette, or three colours), or bytes of
   rows x columns x 3. It is shown as it is, at its own size.
2. Otherwise the variable with the most values, among those of numbers with two
   dimensions at least, the last two being longer than 1 if any variable has
   such. Two variables of the same size: the first one in the file (the order in
   which they were created when an HDF5 file keeps it, by name otherwise, a
   group before the groups in it).

Left out: latitudes and longitudes (by their units, `standard_name` or name),
the variables that another one names in its `coordinates`, `bounds` or
`climatology` attribute, those called `..._bnds`, `..._bnd` or `..._bounds`,
dimension scales and palettes.

The last two dimensions are the rows and the columns. For the others (time,
level...), the first index is drawn.

## How it is drawn

- **Orientation**: the first row at the top, unless the coordinates say that it is
  the southernmost one; then north is put up. The latitude comes from the
  coordinate variable of the rows (CF conventions, projected coordinates and
  `axis` included), from an array of latitudes of the same shape, or, in an
  HDF5 file without dimension scales, from a latitude of the same length in the
  same group. In the same way, columns that go from east to west are turned.
- **Values**: `scale_factor` and `add_offset`, `_Unsigned`; missing are
  `_FillValue`, `missing_value`, what lies outside `valid_min`, `valid_max` or
  `valid_range`, the default fill value of NetCDF (not for bytes), the fill value
  of the HDF5 dataset (when not zero, and not for bytes), infinities and NaN.
  `ScaleFactor`, `Offset` and `MissingValue`, the names of HDF-EOS5, are read too.
- **Colours**: viridis, from the 2nd to the 98th percentile of the values drawn,
  or from the lowest to the highest if those two are equal. Missing values are
  grey. There is no scale beside the picture.
- **Size**: a value is a pixel. Above 4096 pixels a side, one value in 2, 3... is
  kept in both directions; below 512, each value becomes a square, so that the
  longest side reaches 512.

## What is read

CDF-1, CDF-2 and CDF-5, all types, records, records without a count. Arrays of
numbers with two dimensions or more: neither text nor arrays with one dimension.

HDF4 (`.hdf`) and the CDF of NASA, which also uses `.cdf`, are other formats and
are refused. A file is recognized by its first bytes, not by its name.

Numbers are handled as 64-bit floating point: 64-bit integers above 2^53 are
rounded.

## Requirements

[CMake](https://cmake.org/) is used as a build system. To install it, follow
[Debian build instructions](developing_in_debian.md).

[Emscripten SDK](https://emscripten.org/) is required for building
WebAssembly artifacts. To install it, follow the
[Download and Install](https://emscripten.org/docs/getting_started/downloads.html)
guide:

```bash
cd $OPT

# Get the emsdk repo.
git clone https://github.com/emscripten-core/emsdk.git

# Enter that directory.
cd emsdk

# Download and install the latest SDK tools.
./emsdk install latest

# Make the "latest" SDK "active" for the current user. (writes ~/.emscripten file)
./emsdk activate latest
```

## Building the accessor

```bash
# Setup EMSDK and other environment variables. In practice EMSDK is set to be
# $OPT/emsdk.
source $OPT/emsdk/emsdk_env.sh

# Assuming you are in the root level of the cloned repo :
emcmake cmake .
emmake make
```

Once built, you can use and distribute scigrid_1.wasm with your universal tags.

## Documentation

For more details, please visit our documentation at https://bevara.com/documentation/develop/.
