# HD 4113 orbit fitting with separately supplied RV data

[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [HD4113_DR4](HD4113_DR4/) | [fit.py](HD4113_DR4/fit.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.

The PFS input requires separate access. Supply epoch.xml and the RV files expected by fit.py locally.
