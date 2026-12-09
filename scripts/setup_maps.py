"""Download public-domain Natural Earth 110m coastlines once for offline T2 maps."""

from io import BytesIO
from pathlib import Path
import sys
from urllib.request import urlopen
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C


def main():
    """Save coastline shapefile components (geographic degrees) under the project assets directory."""
    target = Path(__file__).resolve().parents[1]/C.CARTOPY_ASSET_DIR
    target.mkdir(parents=True, exist_ok=True)
    with urlopen(C.COASTLINE_URL, timeout=60) as response:
        payload = response.read()
    with ZipFile(BytesIO(payload)) as archive:
        for member in archive.namelist():
            name = Path(member).name
            if name.startswith("ne_110m_coastline.") and Path(name).suffix in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
                (target/name).write_bytes(archive.read(member))
    print(f"Saved Natural Earth coastlines to {target}")


if __name__ == "__main__":
    main()
