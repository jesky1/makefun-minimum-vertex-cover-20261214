import os,sys
sys.setrecursionlimit(10000)

def alpha_mis(n,adj):
    memo={}
    def mis(mask):
        add=0
        while True:
            if not mask:return add
            got=memo.get(mask)
            if got is not None:return add+got
            m=mask;best_v=-1;best_d=-1;reduced=False
            while m:
                lsb=m&-m;v=lsb.bit_length()-1;m^=lsb
                nb=adj[v]&mask;d=nb.bit_count()
                if d==0:mask^=lsb;add+=1;reduced=True;break
                if d==1:mask&=~(lsb|nb);add+=1;reduced=True;break
                if d>best_d:best_d=d;best_v=v
            if reduced:continue
            lsb=mask&-mask;comp=lsb;frontier=lsb
            while frontier:
                nxt=0;f=frontier
                while f:
                    b=f&-f;f^=b;nxt|=adj[b.bit_length()-1]
                frontier=nxt&mask&~comp;comp|=frontier
            if comp!=mask:
                r=mis(comp)+mis(mask&~comp);memo[mask]=r;return add+r
            v=best_v;bit=1<<v
            inc=1+mis(mask&~(adj[v]|bit));exc=mis(mask&~bit)
            r=inc if inc>exc else exc;memo[mask]=r;return add+r
    return mis((1<<n)-1)

def alpha_clique(n,adj):
    full=(1<<n)-1
    cadj=[full&~adj[v]&~(1<<v) for v in range(n)]
    best=0
    # greedy lower bounds: min-degree greedy independent set in G, few tie-breaks
    for mode in range(1):
        P=full;d=0
        while P:
            m=P;bv=-1;bd=1<<30
            while m:
                lsb=m&-m;v=lsb.bit_length()-1;m^=lsb
                dd=(adj[v]&P).bit_count()
                if mode==1:dd=dd*64+((v*37)%64)
                elif mode==2:dd=dd*64+((v*53+11)%64)
                if dd<bd:bd=dd;bv=v
            d+=1;P&=~(adj[bv]|(1<<bv))
        if d>best:best=d
    def expand(P,depth):
        nonlocal best
        verts=[];colors=[];p=P;color=0
        while p:
            color+=1;avail=p
            while avail:
                v=avail.bit_length()-1;lsb=1<<v
                verts.append(v);colors.append(color)
                p&=~lsb;avail&=~lsb;avail&=~cadj[v]
        for i in range(len(verts)-1,-1,-1):
            if depth+colors[i]<=best:return
            v=verts[i];newP=P&cadj[v]
            if newP:expand(newP,depth+1)
            elif depth+1>best:best=depth+1
            P&=~(1<<v)
    expand(full,0)
    return best

def main():
    inp=os.environ.get('MAKEFUN_INPUT_DIR','/input')
    out=os.environ.get('MAKEFUN_OUTPUT_DIR','/output')
    name=os.listdir(inp)[0]
    nums=list(map(int,open(os.path.join(inp,name),'rb').read().split()))
    pos=1;t=nums[0];ans=[]
    for _ in range(t):
        n=nums[pos];m=nums[pos+1];pos+=2
        adj=[0]*n
        for i in range(m):
            u=nums[pos];v=nums[pos+1];pos+=2
            adj[u]|=1<<v;adj[v]|=1<<u
        if m==0:
            ans.append('0');continue
        deg=sum(a.bit_count() for a in adj)
        if deg<=3.2*n:
            a=alpha_mis(n,adj)
        else:
            a=alpha_clique(n,adj)
        ans.append(str(n-a))
    os.makedirs(out,exist_ok=True)
    with open(os.path.join(out,name[:-3]+'.out'),'w') as f:
        f.write('\n'.join(ans)+'\n')
main()
