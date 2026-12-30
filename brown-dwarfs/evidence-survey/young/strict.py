"""Run a separate, full GQ Lup evidence comparison on the ESA CCD replay."""
import nested as nx
nx.cuts=lambda:['strict']
nx.O=nx.O/'strict'
original_write=nx.write
nx.write=lambda s,r:original_write('qc_'+s,r)
import conditional as paired
import sys
if __name__=='__main__':
    action=sys.argv[1]
    if action=='test':nx.validate()
    else:
        i=int(sys.argv[2])
        if action=='run':nx.nested(i%5,i//5,[640,780][i//5])
        elif action=='ratio':paired.full(0,i,16)
        else:raise ValueError(action)

