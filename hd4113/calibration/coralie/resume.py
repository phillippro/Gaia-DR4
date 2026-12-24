"""Collect completed pilots and run production, or resume an interrupted production."""
from sampling import finish
import argparse
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('name');cli.add_argument('--workers',type=int,default=4)
    args=cli.parse_args()
    finish(args.name,args.workers)
