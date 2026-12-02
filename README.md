# i.atcorr2

*i.atcorr2* corrects one raster band for the atmosphere with the 6SV2.1
radiative transfer engine of the
[libsixsv](https://github.com/YannChemin/libsixsv) library. It converts
at-sensor radiance to surface reflectance.

The engine fills a look-up table (LUT) over aerosol optical depth (AOD) and
column water vapour at the wavelength of the band. The correction interpolates
this table. The module is written in C and uses OpenMP.

It is written in C (`main.c`); the manual is `i.atcorr2.md`.

## Dependencies

- GRASS 8 (source tree at `~/dev/grass`, see `MODULE_TOPDIR` in the Makefile)
- `libsixsv1` and `libsixsv-dev`, the Debian packages of
  [libsixsv](https://github.com/YannChemin/libsixsv):

  ```sh
  cd libsixsv && dpkg-buildpackage -us -uc -b
  sudo apt install ../libsixsv1_*.deb ../libsixsv-dev_*.deb
  ```

## Build and install

```sh
make MODULE_TOPDIR=$HOME/dev/grass
make MODULE_TOPDIR=$HOME/dev/grass install
```

## Example

```sh
g.region raster=s2_b04_rad
i.atcorr2 input=s2_b04_rad output=s2_b04_boa wavelength=0.665 \
    sza=28.5 vza=4.0 raa=95.0 doy=180 \
    aod=0.05,0.15,0.30 h2o=1.0,2.5 aod_val=0.12 h2o_val=1.8
```

Set the region to the input raster first. Read the limitations in the manual
before using elevation, per-pixel maps or a 6S conditions file.

## Python version

`i.atcorr2.py`, `sensors.py` and `sensors_csv/` are the earlier Python version,
with `sensor=`, `band=` and `visibility=`. It needs Python bindings that
libsixsv no longer ships, so it is not built or installed. The tests in
`testsuite/` were written for it.
