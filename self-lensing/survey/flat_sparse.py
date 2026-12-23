"""Select only the Parquet pages containing a small set of Gaia DR4 IDs."""

import argparse
import copy
import io
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import thriftpy2
from thriftpy2.protocol.compact import TCompactProtocolFactory
from thriftpy2.utils import deserialize, serialize

from flat_ccd import getrange, lookup, session

# Minimal field map for the Apache Parquet compact protocol, see parquet-format.
# Unused optional fields are deliberately skipped. List tags use ConvertedType.
f = thriftpy2.load_fp(
    io.StringIO("""
struct Schema {1:i32 type,2:i32 type_length,3:i32 repetition_type,4:string name,5:i32 num_children,6:i32 converted_type}
struct Meta {1:i32 type,2:list<i32> encodings,3:list<string> path_in_schema,4:i32 codec,5:i64 num_values,6:i64 total_uncompressed_size,7:i64 total_compressed_size,9:i64 data_page_offset,11:i64 dictionary_page_offset}
struct Chunk {2:i64 file_offset,3:Meta meta_data,4:i64 offset_index_offset,5:i32 offset_index_length}
struct Group {1:list<Chunk> columns,2:i64 total_byte_size,3:i64 num_rows}
struct File {1:i32 version,2:list<Schema> schema,3:i64 num_rows,4:list<Group> row_groups,6:string created_by}
struct Location {1:i64 offset,2:i32 compressed_page_size,3:i64 first_row_index}
struct Index {1:list<Location> page_locations}
struct Values {1:i32 num_values}
struct Header {1:i32 type,2:i32 uncompressed_page_size,3:i32 compressed_page_size,5:Values data_page_header,8:Values data_page_header_v2}
"""),
    module_name="af_ccd_thrift",
)
proto = TCompactProtocolFactory()


def decode(t, b):
    return deserialize(t(), b, proto_factory=proto)


def encode(m):
    return serialize(m, proto_factory=proto)


def lift(reader, foot, group, number, begin=0, stop=None):
    rg = foot.row_groups[group]
    original = rg.columns[number]
    header = copy.deepcopy(original.meta_data)
    count = rg.num_rows
    offsets = decode(
        f.Index, reader(original.offset_index_offset, original.offset_index_length)
    ).page_locations
    first = [p.first_row_index for p in offsets] + [count]
    if stop is None:
        stop = count
    ix = [k for k in range(len(offsets)) if first[k] < stop and first[k + 1] > begin]
    pos = first[ix[0]]
    n = first[ix[-1] + 1] - pos
    lo = offsets[ix[0]].offset
    hi = offsets[ix[-1]].offset + offsets[ix[-1]].compressed_page_size
    dictionary = b""
    if header.dictionary_page_offset is not None:
        d = header.dictionary_page_offset
        dictionary = reader(d, header.data_page_offset - d)
        header.dictionary_page_offset = 4
    pages = reader(lo, hi - lo)
    header.data_page_offset = 4 + len(dictionary)
    header.total_compressed_size = len(dictionary) + len(pages)
    values = 0
    for k in ix:
        page = decode(f.Header, pages[offsets[k].offset - lo :])
        values += (page.data_page_header or page.data_page_header_v2).num_values
    header.num_values = values
    root = copy.copy(foot.schema[0])
    root.num_children = 1
    start = next(
        i for i, x in enumerate(foot.schema) if x.name == header.path_in_schema[0]
    )
    schema = [root] + foot.schema[start : start + len(header.path_in_schema)]
    chunk = f.Chunk(file_offset=4, meta_data=header)
    group = f.Group(
        columns=[chunk], num_rows=n, total_byte_size=header.total_uncompressed_size
    )
    meta = f.File(
        version=foot.version,
        schema=schema,
        num_rows=n,
        row_groups=[group],
        created_by=foot.created_by,
    )
    end = encode(meta)
    file = io.BytesIO(
        b"PAR1" + dictionary + pages + end + len(end).to_bytes(4, "little") + b"PAR1"
    )
    data = pq.ParquetFile(file).read().column(0)
    if len(data) != n:
        raise OSError("Unexpected page row count")
    return data.slice(begin - pos, stop - begin)


def read_at(source, link, tail, size, threads=3):
    foot = decode(f.File, tail[-8 - int.from_bytes(tail[-8:-4], "little") : -8])
    m = pq.read_metadata(io.BytesIO(tail))

    def fetch(offset, n):
        if offset >= size - len(tail):
            begin = offset - size + len(tail)
            return tail[begin : begin + n]
        return getrange(session(), link, f"{offset}-{offset + n - 1}")[0]

    data = []
    for group in range(m.num_row_groups):
        col = m.row_group(group).column(1)
        if col.path_in_schema != "source_id":
            raise OSError("check schema")
        if not col.statistics.min <= source <= col.statistics.max:
            continue
        src = lift(fetch, foot, group, 1)
        ii = np.flatnonzero(src.to_numpy() == source)
        if not len(ii):
            continue
        a, b = int(ii[0]), int(ii[-1]) + 1
        if b - a != len(ii):
            raise OSError("Non-contiguous source")

        def get(j, group=group, a=a, b=b):
            return lift(fetch, foot, group, j, a, b)

        columns = [2, 8, 9, 10, 12, 18]
        with ThreadPoolExecutor(threads) as ex:
            cols = list(ex.map(get, columns))
        names = [
            m.row_group(group).column(j).path_in_schema.split(".")[0] for j in columns
        ]
        data.append(
            pa.Table.from_arrays(
                [src.slice(a, b - a)] + cols, names=["source_id"] + names
            )
        )
    if not data:
        raise KeyError(source)
    return pa.concat_tables(data)


def extract(source, path, threads=3):
    files = lookup(source, path)
    lo, hi = 0, len(files) - 1
    s = session()
    while lo <= hi:
        j = (lo + hi) // 2
        link = files[j]
        tail, size = getrange(s, link, "-65536")
        m = pq.read_metadata(io.BytesIO(tail))
        groups = [m.row_group(k).column(1) for k in range(m.num_row_groups)]
        if any(
            g.path_in_schema != "source_id" or not g.statistics.has_min_max
            for g in groups
        ):
            raise OSError("unexpected schema")
        low, high = (
            min(g.statistics.min for g in groups),
            max(g.statistics.max for g in groups),
        )
        if source < low:
            hi = j - 1
        elif source > high:
            lo = j + 1
        else:
            print(source, link, flush=True)
            return read_at(source, link, tail, size, threads)
    raise KeyError(source)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("source_id", type=int)
    p.add_argument("--manifest", type=Path, default=Path("flat_ccd_md5.txt"))
    args = p.parse_args()
    pq.write_table(
        extract(args.source_id, args.manifest), str(args.source_id) + "_sparse.parquet"
    )
