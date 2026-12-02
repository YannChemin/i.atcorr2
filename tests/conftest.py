"""Fixture for the i.atcorr2 tests: an XY project with small synthetic maps."""

import os

import pytest

import grass.script as gs
from grass.tools import Tools


@pytest.fixture
def tools(tmp_path):
    """Tools in a new project with radiance, AOD, water vapour and elevation maps."""
    project = tmp_path / "atcorr2"
    gs.create_project(project)
    with gs.setup.init(project, env=os.environ.copy()) as session:
        tools = Tools(session=session, overwrite=True)
        tools.g_region(n=20, s=0, e=20, w=0, res=1)
        tools.r_mapcalc(expression="rad = 80.0 + row()")
        tools.r_mapcalc(expression="aod_map = 0.2")
        tools.r_mapcalc(expression="h2o_map = 2.0")
        tools.r_mapcalc(expression="aod_null = if(row() == 1, null(), 0.2)")
        tools.r_mapcalc(expression="elevation = 2000.0")
        yield tools
