"""Tests of i.atcorr2 on synthetic maps."""

import struct

import pytest

from grass.exceptions import CalledModuleError

PARAMS = {
    "input": "rad",
    "wavelength": 0.95,
    "sza": 30,
    "doy": 180,
    "aod": [0.0, 0.2, 0.5],
    "h2o": [1.0, 2.0, 3.0],
}
VALUES = {"aod_val": 0.2, "h2o_val": 2.0}


def correct(tools, output, **kwargs):
    """Run the module with the common parameters, return the output mean."""
    tools.i_atcorr2(output=output, **{**PARAMS, **kwargs})
    return float(tools.r_univar(map=output, format="json")["mean"])


def write_params(path, atmosphere, aerosol):
    """Write a 6S conditions file with an AOD of 0.2."""
    path.write_text(
        f"7\n6 15 10.0 0.0 45.0\n{atmosphere}\n{aerosol}\n0\n0.2\n0\n-1000\n64\n"
    )
    return str(path)


def test_region_does_not_matter(tools):
    """The result covers the input map whatever the computational region is."""
    expected = correct(tools, "full", **VALUES)
    tools.g_region(n=10, s=0, e=10, w=0, res=1)
    correct(tools, "part", **VALUES)
    tools.g_region(raster="part")
    assert tools.g_region(flags="p", format="json")["rows"] == 20
    assert float(tools.r_univar(map="part", format="json")["mean"]) == pytest.approx(
        expected
    )


@pytest.mark.parametrize(
    "maps",
    [
        {"aod_map": "aod_map", "h2o_val": 2.0},
        {"h2o_map": "h2o_map", "aod_val": 0.2},
        {"aod_map": "aod_map", "h2o_map": "h2o_map"},
    ],
)
def test_maps_equal_values(tools, maps):
    """Constant maps give the result of the scene values."""
    expected = correct(tools, "scene", **VALUES)
    assert correct(tools, "pixel", **maps) == pytest.approx(expected, rel=1e-5)


def test_null_in_map_gives_null(tools):
    """A null AOD cell gives a null output cell."""
    correct(tools, "nulls", aod_map="aod_null", h2o_val=2.0)
    assert int(tools.r_univar(map="nulls", format="json")["null_cells"]) == 20


def test_elevation(tools):
    """Elevation in metres equals target_elevation in km and changes the result."""
    sea = correct(tools, "sea", wavelength=0.45, **VALUES)
    scalar = correct(tools, "km", wavelength=0.45, target_elevation=2, **VALUES)
    raster = correct(tools, "m", wavelength=0.45, elevation="elevation", **VALUES)
    assert raster == pytest.approx(scalar, rel=1e-5)
    assert abs(scalar - sea) > 1e-3


def test_parameters_models(tools, tmp_path):
    """The models of a 6S file are used, options override them."""
    tropical = write_params(tmp_path / "tropical.txt", 1, 3)
    expected = correct(
        tools, "option", atmosphere="tropical", aerosol="urban", **VALUES
    )
    default = correct(tools, "default", **VALUES)
    assert expected != pytest.approx(default, rel=1e-4)
    assert correct(tools, "file", parameters=tropical, **VALUES) == pytest.approx(
        expected
    )
    assert correct(
        tools,
        "override",
        parameters=tropical,
        atmosphere="us62",
        aerosol="continental",
        **VALUES,
    ) == pytest.approx(default)


def test_unsupported_models_fail(tools, tmp_path):
    """Models that the engine does not have stop the module."""
    with pytest.raises(CalledModuleError, match="not supported"):
        correct(tools, "bad", parameters=write_params(tmp_path / "a.txt", 8, 1))
    with pytest.raises(CalledModuleError, match="not supported"):
        correct(tools, "bad", parameters=write_params(tmp_path / "b.txt", 6, 5))


def test_lut_is_reused(tools, tmp_path):
    """An existing LUT is read without overwrite and is not changed."""
    lut = tmp_path / "band.lut"
    first = correct(tools, "first", lut=str(lut), **VALUES)
    content = lut.read_bytes()
    again = correct(tools, "again", lut=str(lut), overwrite=False, **VALUES)
    assert again == pytest.approx(first)
    assert lut.read_bytes() == content


def test_lut_wavelength_mismatch_fails(tools, tmp_path):
    """A LUT of another wavelength stops the module."""
    lut = str(tmp_path / "band.lut")
    correct(tools, "first", lut=lut, **VALUES)
    with pytest.raises(CalledModuleError, match="is not in LUT file"):
        correct(tools, "other", lut=lut, wavelength=0.66, **VALUES)


def test_invalid_lut_is_kept(tools, tmp_path):
    """A file that is not a LUT stops the module and is not overwritten."""
    lut = tmp_path / "notes.txt"
    lut.write_text("not a LUT")
    with pytest.raises(CalledModuleError, match="not a usable LUT"):
        correct(tools, "bad", lut=str(lut), **VALUES)
    assert lut.read_text() == "not a LUT"


def test_lut_with_several_wavelengths(tools, tmp_path):
    """The right wavelength is taken from a file with several of them."""
    luts = {}
    for wavelength in (0.45, 0.66, 0.95):
        path = tmp_path / f"{wavelength}.lut"
        correct(tools, "single", lut=str(path), wavelength=wavelength, **VALUES)
        raw = path.read_bytes()
        cells = len(PARAMS["aod"]) * len(PARAMS["h2o"])
        luts[wavelength] = struct.unpack(f"<{4 * cells}f", raw[-16 * cells :])
    header = struct.pack("<2I3i", 0x4C555400, 1, 3, 3, 3)
    axes = struct.pack("<9f", *PARAMS["aod"], *PARAMS["h2o"], *luts)
    values = [
        luts[wavelength][array * 9 + cell]
        for array in range(4)
        for cell in range(9)
        for wavelength in luts
    ]
    cube = tmp_path / "cube.lut"
    cube.write_bytes(header + axes + struct.pack(f"<{len(values)}f", *values))
    for wavelength in luts:
        expected = correct(tools, "expected", wavelength=wavelength, **VALUES)
        result = correct(
            tools, "result", wavelength=wavelength, lut=str(cube), **VALUES
        )
        assert result == pytest.approx(expected, rel=1e-5)


def test_integer_output(tools):
    """Integer output is the reflectance times 10000."""
    floating = correct(tools, "floating", wavelength=0.665, **VALUES)
    integer = correct(tools, "integer", wavelength=0.665, flags="i", **VALUES)
    assert integer == pytest.approx(10000 * floating, abs=1)
    assert tools.r_info(map="integer", format="json")["datatype"] == "CELL"
