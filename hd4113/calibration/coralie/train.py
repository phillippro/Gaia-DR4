"""Start or resume independent pilots separately from production."""
from sampling import *
def arguments():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('name');cli.add_argument('--source',default='extended')
    cli.add_argument('--case',choices=[k for k in OPTIONS if k.startswith('joint')],default='joint')
    cli.add_argument('--workers',type=int,default=4);cli.add_argument('--keep',type=int,default=18000)
    cli.add_argument('--chunks',type=int,default=5);cli.add_argument('--burn',type=int,default=3000)
    cli.add_argument('--proposal');cli.add_argument('--full',action='store_true')
    return vars(cli.parse_args())
if __name__=='__main__':start(**arguments())
