from checkdyn import *
Path=__import__('pathlib').Path
Path('follow/init').mkdir(parents=True,exist_ok=True)
for r in pd.read_csv('stability.csv').itertuples():
 if r.model==22 and r.state=='pass':
  z=np.zeros((4,7))
  cart(22,decode(np.load(f'better22_{r.chain}.npy')[r.step,:-1]),z)
  np.savetxt(f'follow/init/{r.chain}_{r.step}.txt',z,fmt='%.17g')
