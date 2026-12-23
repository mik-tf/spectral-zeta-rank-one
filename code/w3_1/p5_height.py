import height
for n,m,T in (("HP",2,384),("CP",6,512),("HP",3,640)):
    b=min(((float(height.bound(n,m,T,K)[1].upper()) if hasattr(height.bound(n,m,T,K)[1],"upper") else float(height.bound(n,m,T,K)[1])),K) for K in range(2,61))
    print(n,m,T,b,flush=True)
