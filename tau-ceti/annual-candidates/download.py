"""Optional ESA refresh. Originals are already provided in the offline bundle."""

from pathlib import Path
import io, time
import pandas as pd, requests

folder = Path("raw")
folder.mkdir(exist_ok=True)
for sid in pd.read_csv("targets.csv").source_id.unique():
    path = folder / f"{sid}.csv"
    if path.exists():
        continue
    for i in range(4):
        try:
            r = requests.get(
                "https://gea.esac.esa.int/data-server/data",
                params={
                    "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY",
                    "ID": f"Gaia DR4 {sid}",
                    "FORMAT": "csv",
                },
                timeout=180,
            )
            r.raise_for_status()
            frame = pd.read_csv(io.BytesIO(r.content))
            if (
                len(frame) < 1
                or not frame.source_id.eq(sid).all()
                or not r.content.endswith(b"\n")
            ):
                raise ValueError("invalid response")
            path.write_bytes(r.content)
            break
        except Exception as err:
            print(sid, err)
            time.sleep(5 * (i + 1))
    else:
        raise RuntimeError(f"Incomplete download: {sid}")
