fetchdata(){ curl -sSL --max-time 85 "$2" -o "$1" & }
fetchdata epoch.vot 'https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=4847957293278177024&RELEASE=Gaia%20DR4&DATA_STRUCTURE=DATAMODEL_STANDARD&FORMAT=votable'
wait
