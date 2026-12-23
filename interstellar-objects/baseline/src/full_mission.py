from horizons import *
from scan import *
import time

if __name__ == "__main__":
    for n in ("1I", "2I"):
        for i in range(3):
            request(n + "_daily", n, "@-139479", "2014-07-25", "2020-01-21", "1d")
            if (D / (n + "_daily.txt")).exists():
                break
            time.sleep(2)
        a = table(n + "_daily")
        q = table(n)
        a = a[(a[0] < q[0].min()) | (a[0] > q[0].max())]
        print(n, len(a), a[7].min(), a[7].max(), a[7].isna().sum(), flush=True)
