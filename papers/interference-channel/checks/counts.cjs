// Node, no dependencies. Everything below follows from the finite statement.
const assert=require('node:assert/strict')
const ran=(n,i=0)=>Array.from({length:n},(_,k)=>k+i)
const R=new Map(), F=new Map(), names=ran(63,1)
function red(word){
    const v=[]
    for(const a of word){
        assert.ok(names.includes(Math.abs(a)))
        if(v.at(-1)===-a) v.pop()
        else v.push(a)
    }
    return v
}
function read(word,...bits){
    const v=red(word)
    for(const j of bits){
        assert.ok(j>=0 && j<38)
        if(v.length) R.set(v.join(',')+'#'+j,v)
    }
}
function eq(left,right){
    const v=red([...left,...right.slice().reverse().map(i=>-i)])
    if(v.length) F.set(v.join(','),v)
}
const kind=ran(3),D=1,G=ran(3,2),W=5,s=6,u=7,lists=ran(6,6),dur=ran(4,12),sig=ran(2,16),pad=ran(28,18)
const comp=[[D,lists],...G.map(g=>[g,[s,u]]),...dur.map(p=>[p,[u]]),...sig.map(p=>[p,[s]])]
    .flatMap(([p,js])=>js.map(j=>[p,j]))
assert.equal(comp.length,18)
for(const j of lists) read([j],...kind,3,4)
read([-D],...kind)
read([-D,u],4)
read([D],...kind,...ran(4,5),9,10)
for(const g of G) read([g],...kind)
for(const p of dur){ read([p],...kind,12,13); read([p,s],4) }
for(const p of pad) read([p],...ran(5,15))
for(const p of sig) read([p],...kind,11,14)
for(const [i,[p,j]] of comp.entries()){
    read([j],20+i)
    read([j,j],20+i)
    read([p,j],4)
    read([46+i],...kind,4)
}
eq([W],[])
eq([D,W],[D])
eq([D,W],[W,D])
for(const g of G){
    for(const h of [g,-g]) eq([D,W],[W,D,h])
    eq([D,g],[g,D])
}
for(const [i,[p,j]] of comp.entries()){
    const z=46+i
    eq([j,j,z],[p,j])
    eq([j,z],[p,j])
    eq([j,z],[p,j,j])
    eq([j,z],[z,j])
}
const d=names.map(()=>0)
function steps(map,mult){
    let ct=0
    for(const w of map.values()) for(const g of w){ d[Math.abs(g)-1]+=mult; ++ct }
    return ct
}
const nr=steps(R,1),nf=steps(F,3),k=F.size,r=38,b=d.length,a=r+k
const J=1+d.reduce((x,y)=>x+y,0),cells=J-1+b+a
const sizes=d.map(x=>200*(x+1)), paths=ran(a).map(i=>200+2*i)
const m=[...sizes,...paths].reduce((x,y)=>x+y,0), edges=m-(a+b)
const w=6*cells,L=4*m+m*(m-1)-2*edges
console.log({reads:R.size,probes:F.size,readSteps:nr,probeSteps:nf,d,J,cells,m,w,edges,L})
assert.deepEqual([R.size,F.size,J,cells,m,w,L],[352,84,1516,1700,354762,10200,125856431776])
const rep=(n,x)=>ran(n).map(()=>x)
assert.deepEqual(d,[139,...rep(3,35),48,213,278,...rep(4,39),...rep(4,16),...rep(2,15),...rep(28,5),...rep(18,19)])
assert.equal(J,1+nr+3*nf)
for(const g of names) assert.ok(1<g+1 && g+1<sizes[g-1]-g-3)
const M=BigInt(m),H=BigInt(L),ell=2n*H+4n,invEta=8n*ell**2n*H
const K0=64n*M*H**2n,K1=2n**28n*((2n*ell+1n)*K0+M*ell*invEta**2n)
const K2=6n*H**2n*K1+12n*M*H**4n,K3=K1+6n*M*K2,K4=2n**20n*BigInt(J+2)*K3
const q=32n*K4
assert.ok(q>9216n)
console.log({K0,K1,K2,K3,K4,q})
const h=x=>-x*Math.log2(x)-(1-x)*Math.log2(1-x)
console.log('p - h(p) at 0.8, 0.9, and log2(6/5)',0.8-h(0.8),0.9-h(0.9),Math.log2(1.2))
