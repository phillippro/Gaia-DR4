# Blended binary astrometry and planetary recovery

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HD41004-Gaia-DR4](HD41004-Gaia-DR4/) | [README.md](HD41004-Gaia-DR4/README.md), [README.txt](HD41004-Gaia-DR4/HD41004/README.txt), [README.txt](HD41004-Gaia-DR4/HD41004_Empirical_PSF/README.txt), [README.txt](HD41004-Gaia-DR4/HD41004_Joint/README.txt), [README.txt](HD41004-Gaia-DR4/HD41004_images/README.txt) |
| [HD41004_DR4](HD41004_DR4/) | [README.txt](HD41004_DR4/README.txt), [fit.py](HD41004_DR4/fit.py) |
| [HD41004_Empirical_PSF](HD41004_Empirical_PSF/) | [README.txt](HD41004_Empirical_PSF/README.txt), [run.sh](HD41004_Empirical_PSF/run.sh), [analysis.py](HD41004_Empirical_PSF/analysis.py), [basevalidation.py](HD41004_Empirical_PSF/basevalidation.py), [calibrate.py](HD41004_Empirical_PSF/calibrate.py) |
| [HD41004_Image_Fit](HD41004_Image_Fit/) | [README.txt](HD41004_Image_Fit/README.txt), [run.py](HD41004_Image_Fit/run.py), [analysis.py](HD41004_Image_Fit/analysis.py), [figure.py](HD41004_Image_Fit/figure.py), [orbit.py](HD41004_Image_Fit/orbit.py) |
| [HD41004_Injection_Recovery](HD41004_Injection_Recovery/) | [README.txt](HD41004_Injection_Recovery/README.txt), [run.sh](HD41004_Injection_Recovery/run.sh), [analysis.py](HD41004_Injection_Recovery/analysis.py), [basevalidation.py](HD41004_Injection_Recovery/basevalidation.py), [boundary.py](HD41004_Injection_Recovery/boundary.py) |
| [HD41004_Joint_Bayesian](HD41004_Joint_Bayesian/) | [README.txt](HD41004_Joint_Bayesian/README.txt), [run.sh](HD41004_Joint_Bayesian/run.sh), [figure.py](HD41004_Joint_Bayesian/figure.py), [independent.py](HD41004_Joint_Bayesian/independent.py), [joint.py](HD41004_Joint_Bayesian/joint.py) |
| [HD41004_Student](HD41004_Student/) | [README.txt](HD41004_Student/HD41004/README.txt), [fit.py](HD41004_Student/HD41004/fit.py), [reproduce.py](HD41004_Student/reproduce.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
