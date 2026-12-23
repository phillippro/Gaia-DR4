"""Pack window-level AF detections losslessly relative to the CSV export.
Read each original chunk in file order for all subsequent summaries."""

from cdn import base
from pathlib import Path
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

path = base / "data" / "af_windows.parquet"


def frames():
    files = sorted((base / "results").glob("OnboardDetection*.csv.gz"))
    if files:
        for file in files:
            yield pd.read_csv(file)
    else:
        q = pq.ParquetFile(path)
        for i in range(q.num_row_groups):
            yield q.read_row_group(i).to_pandas()


if __name__ == "__main__":
    files = sorted((base / "results").glob("OnboardDetection*.csv.gz"))
    assert len(files) == 31
    with pq.ParquetWriter(
        path,
        pa.Table.from_pandas(pd.read_csv(files[0]), preserve_index=False).schema,
        compression="zstd",
        compression_level=5,
        use_dictionary=[
            "solution_id",
            "wid",
            "virtual_object_flag",
            "sp_variant",
            "g_class",
            "g_priority",
            "xp_offset",
            "g_mag",
            "approx_g",
            "res_ref_time",
        ],
    ) as out:
        for x in frames():
            out.write_table(pa.Table.from_pandas(x, preserve_index=False))
    q = pq.ParquetFile(path)
    print(path.stat().st_size, q.metadata.num_rows, q.num_row_groups)
