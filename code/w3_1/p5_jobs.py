"""W3-1 Pass 5 job list: ray Im s = 1/4 and cuts Re s = 2m-1/2, from the Pass 4 box to Re s = -R0."""
import sys
SP={"HP2":(41,104),"CP6":(25,149),"HP3":(41,207)}   # 2L, R0
for k in sys.argv[1:]:
    L2,R0=SP[k]
    x=-L2
    while x>-2*R0:
        y=max(x-4,-2*R0)
        print(k,"ray%04d"%-x,"H,%d/2,1/4,%d/2,1/4"%(y,x))
        x=y
    x=-L2-4
    while x>-2*R0:
        print(k,"cut%04d"%-x,"H,%d/2,0,%d/2,1/4"%(x,x))
        x-=4
