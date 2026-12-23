from scan import *
import subprocess, hashlib

if __name__ == "__main__":
    a = pd.read_csv(D / "linked.csv")
    with open("cache/tracks", "w") as fp:
        for id, g in a.groupby("source_id"):
            x, y = g.iloc[0], g.iloc[-1]
            dt = y.epoch - x.epoch
            print(
                id,
                x.epoch - 0.00103,
                x.ra,
                x.dec,
                ((y.ra - x.ra + 180) % 360 - 180) * np.cos(np.radians(x.dec)) / dt,
                (y.dec - x.dec) / dt,
                file=fp,
            )
    subprocess.run(
        ["g++", "-O3", str(base / "src" / "cut.cpp"), "-lz", "-o", "cache/cut"],
        check=True,
    )
    for name in sys.argv[1:]:
        p = Path("cache") / (name + ".txt.gz")
        with p.open("rb") as ff:
            print(name, hashlib.file_digest(ff, "sha256").hexdigest(), flush=True)
        with open("cache/" + name + ".csv", "w") as out:
            out.write("source_id,t,ra,dec,station,tag,mag,band,ref\n")
            out.flush()
            subprocess.run(
                ["cache/cut", "cache/tracks", str(p)], stdout=out, check=True
            )
