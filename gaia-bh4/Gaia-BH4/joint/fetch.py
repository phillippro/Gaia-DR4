"""Fetch fresh Gaia tables to refetch/ for comparison with data/."""

from pathlib import Path
from io import BytesIO
from xml.etree import ElementTree as ET
from astropy.table import Table
import requests

out = Path("refetch")
out.mkdir(exist_ok=True)
for sid in ("4373465352415301632", "5318768172295153664", "6081751760764752640"):
    for prefix, kind in [
        ("", "EPOCH_ASTROMETRY"),
        ("r", "EPOCH_PARAMETERS_RVS_SINGLE"),
    ]:
        res = requests.get(
            "https://gea.esac.esa.int/data-server/data",
            params=dict(
                ID="Gaia DR4 " + sid,
                RETRIEVAL_TYPE=kind,
                FORMAT="VOTABLE",
                DATA_STRUCTURE="DATAMODEL_STANDARD",
            ),
            timeout=180,
        )
        res.raise_for_status()
        source = ET.fromstring(res.content).find(".//{*}PARAM[@name='source_id']")
        if source is None or source.get("value") != sid:
            raise ValueError(f"Unexpected Gaia source for {sid} {kind}")
        table = Table.read(BytesIO(res.content), format="votable")
        print(sid, kind, len(table))
        (out / (prefix + sid + ".xml")).write_bytes(res.content)
