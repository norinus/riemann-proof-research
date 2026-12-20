function research048(){
 const abs=x=>x<0n?-x:x, gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
 const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]};
 const z=F(0),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],eq=(a,b)=>a[0]*b[1]===b[0]*a[1],at=(a,k)=>a[k]??z;
 const ck=(x,msg)=>{if(!x)throw Error(msg)};
 function input(q){ck(q.length>=2&&eq(at(q,1),F(1)),"q1");let h=z;for(let k=1;k<q.length;k++)h=add(h,mul(q[k],F(1,k)));ck(eq(h,z),"normalization");let den=1n;for(const v of q)den=den/gcd(den,v[1])*v[1];let a=q.map(v=>v[0]*(den/v[1]));return {a,den,R:a.slice(1).reduce((s,v)=>s+abs(v),den)}}
 function residual(x,n){let r=x.den;for(let k=1;k<x.a.length;k++)r-=x.a[k]*BigInt(Math.floor(n/k));return r}
 const direction=(m,n)=>BigInt(n%(m+1)-n%m);
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 function certify(q,K,m,N=32768,bits=64){
  ck([K,m,N,bits].every(Number.isSafeInteger)&&K>=1&&m>K&&N>=m+1&&bits>=8&&bits<=256,"domain");
  const x=input(q),S=1n<<BigInt(bits);let lo=0n,hi=0n,du=0n;
  for(let n=m;n<=N;n++){let d=direction(m,n),w=BigInt(n)*BigInt(n+1),u=S*residual(x,n)*d;lo+=floor(u,x.den*w);hi+=ceil(u,x.den*w);du+=ceil(S*d*d,w)}
  let tb=ceil(S*x.R*BigInt(m),x.den*BigInt(N+1));lo-=tb;hi+=tb;du+=ceil(S*BigInt(m)**2n,BigInt(N+1));
  let b=lo>0n?lo:hi<0n?hi:0n;ck(du>0n,"D");
  return {lo,hi,du,S,b,t:F(b,du),drop:F(b*b,S*du)};
 }
 function update(q,m,t){let p=Array.from({length:Math.max(q.length,m+2)},(_,i)=>at(q,i));p[m]=add(p[m],mul(t,F(m)));p[m+1]=add(p[m+1],mul(t,F(-m-1)));input(p);return p}
 function audit(graph){let map=new Map(graph.map(x=>[x.id,x]));ck(map.size===graph.length,"duplicate");let active=new Set(),memo=new Map();function visit(k){ck(map.has(k)&&!active.has(k),"cycle/missing");if(memo.has(k))return memo.get(k);active.add(k);let r=map.get(k),ds=r.depends.map(visit);let v=r.status==="verified"&&ds.every(Boolean);active.delete(k);memo.set(k,v);return v}return graph.filter(x=>visit(x.id)).map(x=>x.id)}
 const dec=a=>Number(a[0])/Number(a[1]),str=a=>a.join("/");
 function selfTest(){
  let prefixChecks=0,pointChecks=0,intervalChecks=0,rejected=0;
  const cases=[
   ["positive_mean",[z,F(1),F(-2)],1],
   ["zero_mean",[z,F(1),z,F(-3)],2],
   ["exact_prefix_3",[z,F(1),F(-1),F(-1),F(-2,3)],3],
   ["exact_prefix_4",[z,F(1),F(-1),F(-1),z,F(-5,6)],4],
   ["frozen_prefix_16",[z,F(1),z,F(-3)],16]
  ],out=[];
  for(const [name,q,K] of cases){
   let best=null,idx=0,certified=0;for(let m=K+1;m<=K+8;m++){let c=certify(q,K,m);if(c.b){certified++;if(!best||c.drop[0]*best.drop[1]>best.drop[0]*c.drop[1]){best=c;idx=m}}}
   ck(best&&best.drop[0]>0n,"no certified descent "+name);
   let p=update(q,idx,best.t),x=input(q),y=input(p);
   for(let n=1;n<=Math.max(K,128);n++){let a=residual(x,n),b=residual(y,n),d=direction(idx,n);ck(b*x.den*best.t[1]===y.den*(a*best.t[1]-best.t[0]*d*x.den),"point identity");pointChecks++;if(n<=K){ck(a*y.den===b*x.den,"prefix");prefixChecks++}}
   let check=certify(q,K,idx,65536,80);ck(best.lo*check.S<=check.hi*best.S&&check.lo*best.S<=best.hi*check.S,"interval crosscheck");intervalChecks++;
   out.push({name,K,m:idx,certified,t:str(best.t),guaranteedDrop:str(best.drop),dropDecimal:dec(best.drop),B:[str(F(best.lo,best.S)),str(F(best.hi,best.S))],Dupper:str(F(best.du,best.S))});
  }
  for(const f of [()=>certify(cases[0][1],2,2),()=>certify([z,F(1)],1,2),()=>audit([{id:"x",status:"verified",depends:["x"]}]),()=>audit([{id:"x",status:"verified",depends:["y"]}]),()=>audit([{id:"x",status:"draft",depends:[]},{id:"x",status:"draft",depends:[]}])]){try{f()}catch(e){rejected++;continue}throw Error("bad input accepted")}
  return {cases:out,prefixChecks,pointChecks,intervalChecks,rejected,candidateDirections:40};
 }
 return {selfTest,certify,update,audit,F};
}
if(typeof module!=='undefined'){const R=research048();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
