import requests
url="https://gea.esac.esa.int/data-server/data"
r=requests.get(url,params=dict(RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',ID='2129256395211984000',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_STANDARD'),timeout=160)
print(r.url,r.status_code,len(r.content),r.content[:180]);open('epoch.raw','wb').write(r.content)
