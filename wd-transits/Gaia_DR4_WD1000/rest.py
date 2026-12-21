from fetchwd import *
s=pd.read_csv('targets.csv',dtype=str).source_id.tolist()
batch(sorted(s[250:],key=int),'epochB',15)
