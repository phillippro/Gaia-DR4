#!/usr/bin/env bash
# Run from the downloaded Git directory or extracted ZIP on a Linux transfer host.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
(cd "$here" && sha256sum --quiet --check SHA256SUMS.txt)
if [[ "${1:-}" == "--web" ]]; then
    need_query=0
    for option in "$@"; do
        case "$option" in
            --query) need_query=1 ;;
            --link|--help|-h) need_query=0; break ;;
        esac
    done
    if [[ "$need_query" == 0 ]]; then
        shift
        exec "${SJTU_PYTHON:-python3}" -u "$here/sjtu_web.py" "$@"
    fi
fi
if [[ -n "${SJTU_PYTHON:-}" ]]; then
    py="$SJTU_PYTHON"
else
    envdir="$here/.venv-sjtu"
    [[ -x "$envdir/bin/python" ]] || python3 -m venv "$envdir"
    py="$envdir/bin/python"
    export PATH="$envdir/bin:$PATH"
    deps="$(sha256sum "$here/requirements.txt" | cut -d' ' -f1)"
    if [[ ! -f "$envdir/.deps" ]] || [[ "$(cat "$envdir/.deps")" != "$deps" ]] || [[ ! -x "$envdir/bin/globus" ]]; then
        "$py" -m pip install -r "$here/requirements.txt"
        printf '%s\n' "$deps" > "$envdir/.deps"
    fi
fi
if [[ "${1:-}" == "--web" ]]; then
    shift
    exec "$py" -u "$here/sjtu_web.py" "$@"
fi
if [[ "${1:-}" == "--login-only" && "$#" -eq 1 ]]; then
    exec globus login --no-local-server
fi
if [[ "${1:-}" == "--offline" && "$#" -eq 1 ]]; then
    cd "$here"
    exec "$py" -m unittest -v test_dr4_mirror test_sjtu_preflight test_sjtu_monitor test_sjtu_web test_sjtu_query test_astrometry test_orbit_catalog
fi
if [[ "${1:-}" == "--catalog" ]]; then
    shift
    exec "$py" -u "$here/orbit_catalog.py" "$@"
fi
if [[ "${1:-}" == "--monitor" ]]; then
    shift
    exec "$py" -u "$here/sjtu_monitor.py" "$@"
fi
exec "$py" -u "$here/sjtu_preflight.py" --watch "$@"
