"""Recover the two worked examples and self-contained fixed-orbit solver."""
from select_stars import *
import shutil, sys

TAU = "2452378776434477184"
HD = "553480551264062848"


def prepare_cases(parent):
    source = {}

    def origin(name):
        f = parent / name
        source[name] = digest(f)
        return f

    labels = ["Tau Ceti", "HD 33564 OA"]
    cases = [r for r in read(origin("out/orbits.tsv")) if r["label"] in labels]
    assert [r["source_id"] for r in cases] == [TAU, HD]
    for a in cases:
        h = "H%06d.d" % int(a["HIP"])
        shutil.copyfile(origin("raw/hip2/" + h), DATA / h)
        sid = a["source_id"]
        f = origin("tmp/epoch/" + sid + ".csv")
        (DATA / (sid + ".csv.gz")).write_bytes(gzip.compress(f.read_bytes(), mtime=0))
        ast = index(origin("raw/bright6.csv"))[sid]
        rv = index(origin("raw/rvflags.csv"))[sid]
        a.update(
            catalog_ccd=ast["astrometric_n_good_obs_al"],
            G=ast["phot_g_mean_mag"],
            parallax=ast["parallax"] if sid == HD else "273.8097",
            radial_velocity=rv["radial_velocity"] if sid == HD else "-16.597",
        )
    save(DATA / "case_elements.tsv", cases)
    exp = [
        r
        for r in read(origin("out/espresso_exposures.tsv"))
        if r["era"] == "ESPRESSO19" and r["prod"] == "standard"
    ]
    assert len(exp) == 2078
    save(DATA / "tau_espresso.tsv.gz", exp)
    elo = [
        r
        for r in read(origin("out/velocities.tsv"))
        if r["HD"] == "33564" and r["series"] == "ELODIE"
    ]
    assert len(elo) == 15
    save(DATA / "hd_elodie.tsv", elo)
    # Port the same physical model without the workspace-wide paths module.
    kepler = origin("kepler.py").read_text().split("def Esolve")[1].split("def rvorbit")[0]
    sky = origin("kepler.py").read_text().split("def sky(")[1].split("def pal")[0]
    solver = (
        origin("physical.py")
        .read_text()
        .replace(
            "from paths import *\nfrom kepler import sky,Esolve\n",
            "import numpy as np\nKFAC=2*np.pi*149597870700./86400.\n",
        )
    )
    solver = solver.replace(
        "TWOPI=2*np.pi", "TWOPI=2*np.pi\ndef Esolve" + kepler + "def sky(" + sky
    )
    (HOME / "physical.py").write_text(solver)
    dump(DATA / "case_sources.json", source)


if __name__ == "__main__":
    prepare_cases(Path(sys.argv[1]))
