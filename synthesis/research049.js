function research049(){
 const abs=a=>a<0n?-a:a;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const zero=F(0),add=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],le=(a,b)=>a[0]*b[1]<=b[0]*a[1];
 const ck=(x,msg)=>{if(!x)throw Error(msg)};
 function primesOK(ps){return ps.every((p,i)=>Number.isSafeInteger(p)&&p>=2&&(i===0||p>ps[i-1])&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,j)=>j+2).every(d=>p%d!==0))}
 function terms(ps){ck(primesOK(ps),"prime list");let t=[[1,1]];for(const p of ps){const next=t.map(([d,s])=>{ck(Number.isSafeInteger(d*p),"overflow");return [d*p,-s]});t=t.concat(next)}return t}
 function H(S,m){let a=zero;for(let n=m;n<S.length;n+=m)a=add(a,S[n]);return a}
 function sieve(S,m,ps){ck(Number.isSafeInteger(m)&&m>=1,"m");let a=zero,b=zero;for(const [d,s] of terms(ps)){ck(Number.isSafeInteger(d*m),"overflow");a=add(a,mul(F(s),H(S,d*m)))}for(let j=1;j*m<S.length;j++)if(ps.every(p=>j%p!==0))b=add(b,S[j*m]);return [a,b]}
 function audit(graph){const map=new Map(graph.map(x=>[x.id,x]));ck(map.size===graph.length,"duplicate");const active=new Set(),memo=new Map();function visit(id){ck(map.has(id)&&!active.has(id),"cycle/missing");if(memo.has(id))return memo.get(id);active.add(id);const x=map.get(id),deps=x.depends.map(visit);const v=x.status==="verified"&&deps.every(Boolean);active.delete(id);memo.set(id,v);return v}return graph.filter(x=>visit(x.id)).map(x=>x.id)}
 function selfTest(){
  let sieveChecks=0,collapseChecks=0,abelChecks=0,harmonicChecks=0,blockChecks=0,rejections=0;
  const ps=[2,3,5,7,11,13],seeds=[1,2,3,4,5,6];
  for(const seed of seeds){
   const S=Array.from({length:81},(_,n)=>n===0?zero:F((seed*n*n+3*n+seed)%19-9,n+seed));
   for(let m=1;m<=16;m++){
    for(let k=0;k<=ps.length;k++){const [a,b]=sieve(S,m,ps.slice(0,k));ck(eq(a,b),"sieve identity");sieveChecks++}
    const all=Array.from({length:80},(_,i)=>i+2).filter(p=>primesOK([p])).filter(p=>p<=Math.floor(80/m));
    // Avoid exponentially many subsets: use enough primes for collapse on a short prefix.
    if(m>=6){ck(eq(sieve(S,m,all)[0],S[m]),"collapse");collapseChecks++}
    let a=zero,b=zero;
    for(let n=1;n<S.length;n++){const wR=add(S[n],neg(S[n+1]??zero));a=add(a,mul(F(n%m),wR));b=add(b,S[n])}
    b=add(b,neg(mul(F(m),H(S,m))));ck(eq(a,b),"Abel identity");abelChecks++;
   }
  }
  for(let k=0;k<=ps.length;k++){
   let a=zero,b=F(1);for(const [d,s] of terms(ps.slice(0,k)))a=add(a,F(s,d));
   for(const p of ps.slice(0,k))b=mul(b,F(p-1,p));ck(eq(a,b),"Euler product");harmonicChecks++;
  }
  let lower=zero,expected=zero;const examples=[];
  for(let j=1;j<=20;j++){
   const n=2n**BigInt(j),next=2n*n;
   const blockMass=add(F(1,next),neg(F(1,2n*next)));
   const blockLower=mul(F(n,j+1),blockMass);
   ck(eq(blockLower,F(1,4*(j+1))),"dyadic lower");
   lower=add(lower,blockLower);expected=add(expected,F(1,4*(j+1)));ck(eq(lower,expected),"harmonic lower");blockChecks++;
   if([1,4,8,16,20].includes(j))examples.push({j,lower:lower.join("/")});
  }
  for(const f of [()=>terms([2,2]),()=>terms([2,4]),()=>sieve([zero],0,[]),()=>audit([{id:"a",status:"verified",depends:["a"]}]),()=>audit([{id:"a",status:"verified",depends:["b"]}]),()=>audit([{id:"a",status:"draft",depends:[]},{id:"a",status:"open",depends:[]}])]){try{f()}catch(e){rejections++;continue}throw Error("invalid input accepted")}
  return {sieveChecks,collapseChecks,abelChecks,harmonicChecks,blockChecks,rejections,examples}
 }
 return {selfTest,sieve,audit,F};
}
if(typeof module!=='undefined'){module.exports=research049();if(require.main===module)console.log(JSON.stringify(module.exports.selfTest(),null,2));}
