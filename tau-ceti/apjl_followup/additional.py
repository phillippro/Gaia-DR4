"""Extend detector coverage to all other bright NSS sources and two pilots."""
import json
from paths import *
from select_epochs import urls
def main():
    bright=out('bright_nss')
    prior=out('targets')
    pilots={v[-1] for v in PILOTS.values()}
    ids=set(bright.source_id)|pilots
    extra=sorted(ids-set(prior.source_id))
    assert len(ids)==226 and len(extra)==79
    save('extra_targets',pd.DataFrame(dict(source_id=extra,pilot=[k in pilots for k in extra])))
    req={f'more_{j:02d}.raw':url for j,url in enumerate(urls(extra))}
    (OUT/'more_requests.json').write_text(json.dumps(req,indent=2)+'\n')
    print('Extra stars',len(extra),'in',len(req),'packets')
if __name__=='__main__':main()
