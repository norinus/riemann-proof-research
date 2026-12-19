function research047(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const z=F(0),o=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),ab=a=>[abs(a[0]),a[1]],le=(a,b)=>a[0]*b[1]<=b[0]*a[1],eq=(a,b)=>le(a,b)&&le(b,a),at=(a,k)=>a[k]??z,sum=a=>a.reduce(add,z),str=a=>a.join("/"),dec=a=>Number(a[0])/Number(a[1]);
 const ck=(x,m)=>{if(!x)throw Error(m)};
 function mu(n){let s=1;for(let p=2;p*p<=n;p++){if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}}return n>1?-s:s}
 function normalize(q){return sum(q.slice(1).map((v,i)=>div(v,F(i+1))))}
 function A(q,n){return sum(q.slice(1).map((v,i)=>mul(v,F(Math.floor(n/(i+1))))))}
 const r=(q,n)=>sub(o,A(q,n));
 function plus(q,p){return Array.from({length:Math.max(q.length,p.length)},(_,i)=>add(at(q,i),at(p,i)))}
 function direction(k,t){const p=Array(k+2).fill(z);p[k]=t;p[k+1]=neg(mul(t,F(k+1,k)));return p}
 function repair(q,K){
  ck(Number.isSafeInteger(K)&&K>=2,"K");ck(eq(at(q,1),o)&&eq(normalize(q),z),"q input");
  const p=Array(K+2).fill(z),rr=Array.from({length:K+1},(_,n)=>n?r(q,n):z),dr=rr.map((v,n)=>n>=2?sub(v,rr[n-1]):z);
  for(let k=2;k<=K;k++){for(let d=2;d<=k;d++)if(k%d===0)p[k]=add(p[k],mul(F(mu(k/d)),dr[d]))}
  const S=sum(p.slice(2,K+1).map((v,i)=>div(ab(v),F(i+2))));
  p[K+1]=neg(mul(F(K+1),normalize(p)));
  const prefix=sum(rr.slice(2).map((v,i)=>div(sq(v),F((i+2)*(i+3)))));
  const diff=sum(dr.slice(2).map((v,i)=>div(sq(v),F((i+2)**2))));
  ck(le(diff,mul(F(5),prefix)),"difference energy");
  ck(le(sq(S),mul(F(25*K),prefix)),"coefficient bound");
  const qp=plus(q,p);
  ck(eq(normalize(p),z)&&eq(normalize(qp),z),"normalization");
  for(let n=1;n<=K;n++){ck(eq(A(p,n),rr[n]),"repair identity");ck(eq(r(qp,n),z)&&eq(at(qp,n),F(mu(n))),"exact prefix / Mobius")}
  return {p,qp,S,prefix};
 }
 function energy(q,N=8192,bits=72){
  ck(eq(normalize(q),z)&&eq(at(q,1),o),"energy domain");
  let den=1n;for(const v of q)den=den/gcd(den,v[1])*v[1];const a=q.map(v=>v[0]*(den/v[1])),active=a.map((v,k)=>[k,v]).filter(([k,v])=>k&&v);
  let R=den;for(const [k,v] of active)if(k>=2)R+=abs(v);
  const S=1n<<BigInt(bits);let lo=0n,hi=0n;
  for(let n=1;n<=N;n++){let v=den;for(const [k,c] of active)v-=c*BigInt(Math.floor(n/k));const u=v*v*S,d=den*den*BigInt(n)*BigInt(n+1);lo+=u/d;hi+=(u+d-1n)/d}
  const u=R*R*S,d=den*den*BigInt(N+1);hi+=(u+d-1n)/d;
  return {lo:F(lo,S),hi:F(hi,S)}
 }
 const show=e=>({lo:str(e.lo),hi:str(e.hi),loDecimal:dec(e.lo),hiDecimal:dec(e.hi)});
 function audit(records){const map=new Map(records.map(x=>[x.id,x]));ck(map.size===records.length,"duplicate");const seen=new Map(),active=new Set();function visit(id){ck(map.has(id)&&!active.has(id),"missing or cycle");if(seen.has(id))return seen.get(id);active.add(id);const r=map.get(id),deps=r.depends.map(visit);const ok=r.status==="verified"&&deps.every(Boolean);active.delete(id);seen.set(id,ok);return ok}return records.filter(r=>visit(r.id)).map(r=>r.id)}
 function selfTest(){
  const seed=[z,o,F(-1),F(-1),F(-2,3)];let harmonic=0,repairs=0,prefixChecks=0,tailChecks=0;
  for(let K=2;K<=64;K++){const H=[z];for(let i=1;i<=K;i++)H.push(add(H[i-1],F(1,i)));ck(le(sum(Array.from({length:K},(_,i)=>sq(H[Math.floor(K/(i+1))]))),F(5*K)),"harmonic");harmonic++}
  for(let i=0;i<16;i++){let q=plus(seed,direction(2,F(i-8,5)));q=plus(q,direction(5,F((i*7)%13-6,7)));q=plus(q,direction(9,F((i*3)%11-5,4)));
   for(let K of [2,3,5,8,13,21]){const v=repair(q,K);repairs++;prefixChecks+=K;
    for(let n=K+1;n<=K+24;n++){ck(le(ab(A(v.p,n)),mul(F(K+1),v.S)),"tail pointwise");tailChecks++}
   }
  }
  const t=r(seed,4),better=plus(seed,direction(4,t));ck(eq(t,F(2,3)),"extension coefficient");ck(eq(r(better,4),z),"extension");
  const bad=plus(plus(seed,direction(4,F(-1,2))),direction(5,F(-2))),u=r(bad,4),worse=plus(bad,direction(4,u));ck(eq(u,F(7,6))&&eq(r(worse,4),z),"bad extension");
  const eb=energy(seed),ea=energy(better),ec=energy(bad),ed=energy(worse);
  ck(!le(eb.lo,ea.hi),"strict improvement");ck(!le(ed.lo,ec.hi),"strict worsening");
  for(const q of [seed,better,bad,worse])for(let n=1;n<=3;n++)ck(eq(r(q,n),z),"prefix preserved");
  const exact=repair(seed,4);ck(exact.qp.length===better.length&&exact.qp.every((v,i)=>eq(v,better[i])),"independent repair equals extension");
  let rejected=0;for(const a of [[{id:"x",status:"draft",depends:["x"]}],[{id:"x",status:"verified",depends:["missing"]}],[{id:"x",status:"draft",depends:[]},{id:"x",status:"draft",depends:[]}]]){try{audit(a)}catch(e){rejected++;continue}throw Error("bad graph accepted")}
  return {harmonic,repairs,prefixChecks,tailChecks,rejected,better:{coefficient:str(t),before:show(eb),after:show(ea)},worse:{coefficient:str(u),before:show(ec),after:show(ed)}};
 }
 return {selfTest,repair,energy,audit};
}
if(typeof module!=='undefined'){const R=research047();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
