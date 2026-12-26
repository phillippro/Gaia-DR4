"""Follow-up selection, independent of velocity amplitudes."""
from paths import *
from select_epochs import urls
import json
def main():
    a=out('bright_nss')
    flags=inp('rvflags')
    d=flags[flags.source_id.isin(a.source_id)].sort_values('source_id')
    assert d.source_id.nunique()==len(d)==224
    d['primary']=d.source_id.isin(out('targets').source_id)
    d['candidate']=d.source_id.isin(out('candidate_window').source_id)
    save('epoch_availability',d)
    ids=d.loc[d.has_epoch_rv].sort_values(['primary','source_id'],ascending=[False,True]).source_id.to_list()
    assert len(ids)==195
    packets={f'rvs_{i:02d}.raw':u for i,u in enumerate(urls(ids,'EPOCH_PARAMETERS_RVS_SINGLE',20))}
    (OUT/'rvs_requests.json').write_text(json.dumps(packets,indent=2)+'\n')
    print(len(ids),'of',len(d),'in',len(packets),'packets')
if __name__=='__main__':main()
