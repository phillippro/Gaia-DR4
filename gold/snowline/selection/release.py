"""Stream the public 4,141,690-row OpenOrbit v2.4 FITS release using bounded memory."""
import argparse
from hashlib import sha256
import io
from pathlib import Path
import sys
import warnings

import numpy as np
import pandas as pd
from frames import INPUT, raw, DEFAULT_ARCHIVE, require

URL = "https://caltech.app.box.com/index.php?rm=box_download_shared_file&shared_name=m90be6hpsjypknrwswkfvw2npiqfotc3&file_id=f_2663043674393"
LENGTH = 5214430080
DIGEST = "c57891ee4b803721f54d1a0fa8320c663c01aaa30d0c72f3e0c9ec40a1b8ade8"
OFFSET = 40320
RECORD = 1259
COUNT = 4141690
RELEASE = INPUT / "release"
COLUMNS = """source_id sample flag_bits phot_g_mean_mag bp_rp period_days sigma_period_days
eccentricity sigma_eccentricity a0_mas sigma_a0_mas inclination_deg parallax_fitted_mas
parallax_corrected_mas parallax_bias_mas sigma_parallax_mas mass_function_msun
mass_function_uncorrected_msun n_epochs visibility_periods reduced_chi2_orbit k
gap runner_up_period lp_ess lp_a0_over_error lp_P_025 lp_P_16 lp_P_50 lp_P_84 lp_P_975
lp_fm_16 lp_fm_50 lp_fm_84 lp_prob_P_gt_1p3 gaia_parallax gaia_parallax_error
ipd_frac_multi_peak ipd_frac_odd_win ipd_gof_harmonic_amplitude radial_velocity
radial_velocity_error rv_renormalised_gof rv_expected_sig_to_noise
unreliable_astrometry unreliable_g_photometry blended rv_assumed_sb2 perspective_corrected template_used
rv_nb_transits fraction_double_lined ag teff logg mh""".split()


def header(data):
    from astropy.io import fits

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", fits.verify.VerifyWarning)
        warnings.filterwarnings("ignore", message="File may have been truncated.*")
        with fits.open(io.BytesIO(data), memmap=False) as f:
            table = f[1]
            dt = table.columns.dtype.newbyteorder(">")
            require(
                table.fileinfo()["datLoc"] == OFFSET
                and dt.itemsize == RECORD
                and table.header["NAXIS2"] == COUNT,
                "Unexpected FITS layout",
            )
            require(all(k in dt.names for k in COLUMNS), "Unexpected columns")
            require(
                not any(
                    c.bzero or c.bscale not in (None, 1) for c in table.columns if c.name in COLUMNS
                ),
                "FITS scaling requires a different reader",
            )
            return dt, {c.name for c in table.columns if c.format == "L"}


def wanted():
    d, _ = raw(DEFAULT_ARCHIVE)
    ix = d.index
    for file, sep in [("hosts.tsv", "\t"), ("validation_hosts.csv.gz", ","), ("overlap.tsv", "\t")]:
        v = pd.read_csv(INPUT / file, sep=sep, usecols=["source_id"])
        ix = ix.union(v.source_id)
    return np.sort(ix.to_numpy(dtype="int64"))


def keep(v, ids):
    lo, hi = np.searchsorted(ids, [v["source_id"][0], int(v["source_id"][-1]) + 1])
    targeted = np.isin(v["source_id"].astype("int64"), ids[lo:hi], assume_unique=True)
    # Guard bands accommodate differences between TAP and FITS precision.
    nearby = ((v["gaia_parallax"] >= 4.9) | (v["parallax_fitted_mas"] >= 4.9)) & (
        v["phot_g_mean_mag"] < 15.2
    )
    return targeted | nearby


def decode(v, logical):
    out = {}
    for k in COLUMNS:
        a = v[k]
        if k in logical:
            require(np.isin(a, [70, 84]).all(), "Null or invalid logical flag " + k)
            a = a == 84
        elif a.dtype.kind == "S":
            a = np.char.strip(a.astype(str))
        else:
            a = a.astype(a.dtype.newbyteorder("="))
        out[k] = a
    return pd.DataFrame(out)


def blocks(path, pipe):
    done = 0
    while done < LENGTH:
        fin = sys.stdin.buffer if str(path) == "-" else Path(path).open("rb", buffering=1024 ** 2)
        try:
            while done < LENGTH:
                buf = fin.read(min(8 * 1024 ** 2, LENGTH - done))
                if not buf:
                    break
                done += len(buf)
                yield buf
        finally:
            if fin is not sys.stdin.buffer:
                fin.close()
        if done < LENGTH:
            require(pipe, "Truncated FITS")
            print("Resume byte", done, flush=True)


def stream(path, out, pipe=False):
    ids = wanted()
    out.mkdir(exist_ok=True, parents=True)
    idlist = np.empty(COUNT, dtype="int64")
    digest = sha256()
    parts = []
    n = zero = g16 = 0
    dt = None
    tail = b""
    for i, buf in enumerate(blocks(path, pipe)):
        digest.update(buf)
        buf = tail + buf
        if dt is None:
            if len(buf) < OFFSET + RECORD:
                tail = buf
                continue
            dt, logical = header(buf[: OFFSET + RECORD])
            buf = buf[OFFSET:]
        take = min(len(buf) // RECORD, COUNT - n)
        if not take:
            tail = buf
            continue
        v = np.frombuffer(buf, dtype=dt, count=take)
        tail = buf[RECORD * take :]
        keys = v["source_id"].astype(np.int64)
        require(
            (n == 0 or keys[0] > idlist[n - 1]) and (np.diff(keys) > 0).all(),
            "Unordered source IDs",
        )
        idlist[n : n + take] = keys
        n += take
        zero += int((v["flag_bits"] == 0).sum())
        g16 += int((v["phot_g_mean_mag"] < 16).sum())
        select = keep(v, ids)
        if select.any():
            parts.append(decode(v[select], logical))
        if i % 10 == 0:
            print("FITS rows", n, "selected", sum(map(len, parts)), flush=True)
    require(digest.hexdigest() == DIGEST and n == COUNT, "Public release checksum mismatch")
    require(zero == 3670350 and g16 == 3298060, "Catalogue validation totals differ")
    v = pd.concat(parts, ignore_index=True)
    require(v.source_id.is_unique and v.source_id.is_monotonic_increasing, "Invalid source order")
    v.to_parquet(out / "openorbit.parquet", index=False, compression="zstd", compression_level=9)
    pd.DataFrame(dict(source_id=idlist)).to_parquet(
        out / "source_ids.parquet",
        compression="zstd",
        use_dictionary=False,
        column_encoding="DELTA_BINARY_PACKED",
        index=False,
    )
    pd.DataFrame(
        [
            dict(
                sha256=digest.hexdigest(),
                bytes=LENGTH,
                rows=n,
                zero=zero,
                G_lt_16=g16,
                retained=len(v),
            )
        ]
    ).to_csv(out / "catalogue.tsv", index=False, sep="\t")
    print("Verified public FITS", digest.hexdigest(), n, zero, g16, len(v), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", help="Release FITS, named pipe, or '-' for stdin")
    p.add_argument("--out", type=Path, default=RELEASE)
    p.add_argument(
        "--pipe", action="store_true", help="Reopen a FIFO on EOF to continue at the reported byte"
    )
    a = p.parse_args()
    stream(a.path, a.out, a.pipe)
