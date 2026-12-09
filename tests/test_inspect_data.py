"""Verify data diagnostics against synthetic files with known integrals and NaNs."""

import math

import numpy as np
import pytest
import xarray as xr

import config as C
from scripts.inspect_data import SECONDS_PER_YEAR, inspect_file, main


def test_lowercase_nox_global_integral(tmp_path, capsys):
    """A uniform unit flux integrates to Earth's area times seconds per year (kg)."""
    path = tmp_path / "synthetic.nc"
    ds = xr.Dataset(
        {"nox": (("time", "lev", "lat", "lon"), np.ones((1, 1, 2, 4)),
                 {"units": "kg/m2/s"})},
        coords={"time": [0], "lev": [1], "lat": [-45, 45], "lon": [-135, -45, 45, 135]},
    )
    ds.to_netcdf(path)
    assert inspect_file(path)
    output = capsys.readouterr().out
    actual = float(output.split("Annual NOx: ")[1].split()[0])
    assert actual == pytest.approx(4*math.pi*C.EARTH_RADIUS_M**2*SECONDS_PER_YEAR, rel=1e-7)


def test_contrail_nan_diagnostic(tmp_path, capsys):
    """Report missing EF values explicitly rather than silently dropping them."""
    path = tmp_path / "LONG_01.npz"
    np.savez(path, ef=np.array([1.0, np.nan, -2.0, 0.0]))
    assert inspect_file(path)
    assert "ef NaNs: 1/4" in capsys.readouterr().out


def test_unrecognized_nox_units_fail(tmp_path, capsys):
    """Do not integrate a mixing ratio as an emissions flux."""
    path = tmp_path / "wrong_units.nc"
    xr.Dataset({"NOx": ("lat", [1.0], {"units": "mol/mol"})}).to_netcdf(path)
    assert not inspect_file(path)
    assert "unsupported flux units" in capsys.readouterr().out


def test_inventory_excludes_test_scratch(tmp_path, monkeypatch, capsys):
    """Synthetic test files must not be mistaken for coursework datasets."""
    scratch = tmp_path / ".pytest_tmp"
    scratch.mkdir()
    (scratch / "fake.nc").write_text("not a dataset", encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["inspect_data.py", str(tmp_path)])
    assert main() == 0
    assert "fake.nc" not in capsys.readouterr().out
