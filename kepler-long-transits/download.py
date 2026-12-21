"""Download and prepare the public observations for this project."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from archive import run
if __name__ == '__main__':
    run("kepler-long-transits")
