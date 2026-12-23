function research051(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),ab=a=>[abs(a[0]),a[1]],le=(a,b)=>a[0]*b[1]<=b[0]*a[1],eq=(a,b)=>le(a,b)&&le(b,a),str=a=>a.join("/"),max0=a=>a[0]<0n?F(0):a,ck=(v,msg)=>{if(!v)throw Error(msg)};
 function sieve(n){ck(Number.isSafeInteger(n)&&n>=2&&n<=2000000,"invalid sieve limit");const p=new Uint8Array(n+1);p.fill(1,2);for(let k=2;k*k<=n;k++)if(p[k])for(let j=k*k;j<=n;j+=k)p[j]=0;const pi=new Int32Array(n+1),ps=[];for(let k=2;k<=n;k++){pi[k]=pi[k-1]+p[k];if(p[k])ps.push(k)}return {pi,ps}}
 function validate(Y,Z){ck(Number.isSafeInteger(Y)&&Number.isSafeInteger(Z)&&Y>=2&&Z>=Y&&5*Z<Y*Y&&5*Z<=2000000,"require 2<=Y<=Z and 5Z<Y^2, implementation limit")}
 function cert(Y,Z){validate(Y,Z);const {pi}=sieve(4*Z),P=pi[4*Z]-pi[3*Z];const lower=max0(sub(div(F(P*P),add(F(32n*BigInt(Z)**2n,Y),F(60*Z))),F(2,Y)));return {Y,Z,P,lower}}
 function alpha(ps,y){return ps.filter(p=>p<=y).reduce((s,p)=>mul(s,F(p-1,p)),F(1))}
 function audit(graph){const map=new Map(graph.map(n=>[n.id,n]));ck(map.size===graph.length,"duplicate");const active=new Set(),memo=new Map();function visit(id){ck(map.has(id)&&!active.has(id),"cycle or missing");if(memo.has(id))return memo.get(id);active.add(id);const x=map.get(id),deps=x.depends.map(visit);active.delete(id);const v=x.status==="verified"&&deps.every(Boolean);memo.set(id,v);return v}return graph.filter(n=>visit(n.id)).map(n=>n.id)}
 function selfTest(){
  let countChecks=0,pairChecks=0,prefixChecks=0,tailChecks=0,certificateChecks=0,cancellationChecks=0,rejections=0;
  const examples=[];
  for(const [Y,Z] of [[11,22],[16,24],[24,48],[32,64],[48,96],[64,128],[96,192],[128,256]]){
   const c=cert(Y,Z),{pi,ps}=sieve(5*Z),ys=[Y,Math.floor((Y+Z)/2),Z],as=ys.map(y=>alpha(ps,y));
   const counts=ys.map(y=>{const arr=[0];const primes=ps.filter(p=>p<=y);for(let j=1;j<5*Z;j++){const rough=primes.every(p=>j%p!==0)?1:0;arr[j]=arr[j-1]+rough;const want=1+Math.max(0,pi[j]-pi[y]);ck(arr[j]===want,"rough prime identity");countChecks++}return arr});
   const weights=[[F(1),F(0),F(0)],[F(0),F(0),F(1)],[F(1,3),F(1,3),F(1,3)],[F(-20),F(10),F(11)],[F(1000000),F(-2000000),F(1000001)],[F(-7,3),F(5,2),F(5,6)]];
   if(!eq(as[0],as[2]))weights.push([div(neg(as[2]),sub(as[0],as[2])),F(0),div(as[0],sub(as[0],as[2]))]);
   for(let i=0;i<weights.length;i++){
    const a=weights[i];ck(eq(a.reduce(add,F(0)),F(1)),"sum weights");const A=a.reduce((s,x,k)=>add(s,mul(x,as[k])),F(0));if(i===6){ck(eq(A,F(0)),"exact density cancellation");cancellationChecks++}
    const h=j=>sub(mul(A,F(j)),a.reduce((s,x,k)=>add(s,mul(x,F(counts[k][j]))),F(0)));
    const energy=j=>mul(sq(h(j)),F(1,BigInt(j)*BigInt(j+1)));
    let e1=F(0),e2=F(0);
    for(let j=Math.ceil(Y/2);j<=Y;j++){ck(eq(h(j),sub(mul(A,F(j)),F(1))),"prefix identity");prefixChecks++;e1=add(e1,energy(j))}
    const pref=sub(mul(F(Y,8),sq(A)),F(2,Y));ck(le(pref,e1),"prefix lower");prefixChecks++;
    for(let j=2*Z;j<3*Z;j++){const delta=sub(h(j+2*Z),h(j)),gap=pi[j+2*Z]-pi[j];ck(eq(delta,sub(mul(F(2*Z),A),F(gap)))&&gap>=c.P,"prime pair difference");pairChecks++;e2=add(e2,add(energy(j),energy(j+2*Z)))}
    const v=max0(sub(F(c.P),mul(F(2*Z),ab(A)))),tail=mul(sq(v),F(1,60*Z));ck(le(tail,e2),"tail lower");tailChecks++;
    const e=add(e1,e2);ck(le(c.lower,e),"combined exact lower");certificateChecks++;
    if(i===6)examples.push({Y,Z,P:c.P,A:str(A),weights:a.map(str),partialEnergyFloor6:(e[0]*1000000n/e[1]).toString(),lower:str(c.lower)});
   }
  }
  for(const f of [()=>cert(10,20),()=>cert(30,29),()=>audit([{id:"x",depends:["x"],status:"draft"}]),()=>audit([{id:"x",depends:["y"],status:"draft"}]),()=>audit([{id:"x",depends:[],status:"draft"},{id:"x",depends:[],status:"draft"}])]){try{f()}catch(e){rejections++;continue}throw Error("invalid input accepted")}
  const bounds=[100,1000,10000,100000].map(Y=>{const c=cert(Y,2*Y);return {...c,lower:str(c.lower),floor6:(c.lower[0]*1000000n/c.lower[1]).toString()}});
  return {countChecks,pairChecks,prefixChecks,tailChecks,certificateChecks,cancellationChecks,rejections,examples,bounds};
 }
 return {selfTest,cert,audit};
}
if(typeof module!=='undefined'){module.exports=research051();if(require.main===module)console.log(JSON.stringify(module.exports.selfTest(),null,2));}
