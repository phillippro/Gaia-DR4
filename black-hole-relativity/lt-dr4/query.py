import requests, sys

ids = "(4477619404565816448,6081751760764752640,4072369144058313216)"


def ask(query, name):
    r = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(
            REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query.replace("@", ids)
        ),
        timeout=100,
    )
    r.raise_for_status()
    print(name, r.status_code, len(r.content), r.text[:420], flush=True)
    if r.ok:
        open(name + ".csv", "wb").write(r.content)


if __name__ == "__main__":
    ask(sys.argv[1], sys.argv[2])
