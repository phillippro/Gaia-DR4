import requests


def query(t, file):
    r = requests.get(
        "https://archive.eso.org/tap_obs/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=t),
        timeout=100,
    )
    print(r.status_code, r.text[:250], flush=True)
    open(file, "wb").write(r.content)


if __name__ == "__main__":
    query(
        "select * from ivoa.obscore where 1=INTERSECTS(s_region,circle('ICRS',262.1712,-0.5811,0.005))",
        "eso.csv",
    )
