from infer import *
# first-order contrast and timing diagnostic, no spectroscopic deblending
x=pd.read_csv('samples.csv')
z=x[x.model.astype(str)=='22'];print(np.percentile(-2.5*np.log10(z.shareCD/(1-z.shareCD)),[16,50,84]))
print(z.groupby('chain')[['Px','mB','mC','mD','shareCD','ex','AL_rms','APO_rms']].median().round(4))
