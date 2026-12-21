set -e
python scan.py > finalstats
python coverage.py > coverage_log
python ccdcheck.py > debug
python model.py > fitlog
python edge.py > edgelog
python decisions.py > decisionlog
python trend.py > trendlog
python alias.py > aliaslog
