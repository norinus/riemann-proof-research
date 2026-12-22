function research050(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],le=(a,b)=>a[0]*b[1]<=b[0]*a[1],str=a=>a.join("/"),ck=(x,msg)=>{if(!x)throw Error(msg)};
 function primes(y){ck(Number.isSafeInteger(y)&&y>=2&&y<=100000,"invalid cutoff");const out=[];for(let k=2;k<=y;k++)if(out.every(p=>p*p>k||k%p!==0))out.push(k);return out}
 function product(ps){return ps.reduce((a,p)=>mul(a,F(p-1,p)),F(1))}
 function divisors(ps){let ds=[[1,1]];for(const p of ps){ck(Number.isSafeInteger(ds.at(-1)[0]*p),"overflow");ds=ds.concat(ds.map(([d,s])=>[d*p,-s]))}return ds}
 function rough(ps,j){return ps.every(p=>j%p!==0)}
 function direct(m,n,ds,A){let v=F(0);for(const [d,s] of ds)v=add(v,F(s*(n%(m*d)),d));return sub(v,mul(A,F(n%m)))}
 function discrepancy(m,n,ps,A){const j=Math.floor(n/m);let c=0;for(let k=1;k<=j;k++)if(rough(ps,k))c++;return mul(F(m),sub(mul(A,F(j)),F(c)))}
 function blockLower(m,y,A){let total=F(0);for(let j=Math.ceil(y/2);j<y;j++){const v=sub(mul(A,F(j)),F(1));total=add(total,mul(F(m,BigInt(j)*BigInt(j+1)),mul(v,v)))}return total}
 function audit(graph){const map=new Map(graph.map(x=>[x.id,x]));ck(map.size===graph.length,"duplicate");const active=new Set(),memo=new Map();function visit(id){ck(map.has(id)&&!active.has(id),"cycle or missing");if(memo.has(id))return memo.get(id);active.add(id);const x=map.get(id),deps=x.depends.map(visit);const v=x.status==="verified"&&deps.every(Boolean);active.delete(id);memo.set(id,v);return v}return graph.filter(x=>visit(x.id)).map(x=>x.id)}
 function selfTest(){let directChecks=0,jumpChecks=0,spanChecks=0,blockChecks=0,productChecks=0,lowerChecks=0,rejections=0;const examples=[];
 for(const y of [2,3,5,7,11,13,17]){const ps=primes(y),ds=divisors(ps),A=product(ps);
 for(const m of [2,3,5]){
  const sum=ds.reduce((a,[d,s])=>add(a,F(s,d)),F(0));ck(eq(sum,A),"zero sum");spanChecks++;
  for(let n=1;n<=150;n++){
   const g=direct(m,n,ds,A);ck(eq(g,discrepancy(m,n,ps,A)),"sieve discrepancy");directChecks++;
   const jump=sub(g,direct(m,n-1,ds,A));const want=n%m===0?mul(F(m),sub(A,F(rough(ps,n/m)?1:0))):F(0);ck(eq(jump,want),"jump");jumpChecks++;
  }
  for(let j=1;j<=20;j++){let s=F(0);for(let n=m*j;n<m*(j+1);n++)s=add(s,F(1,BigInt(n)*BigInt(n+1)));ck(eq(s,F(1,BigInt(m)*BigInt(j)*BigInt(j+1))),"dilation mass");blockChecks++}
 }}
 for(const y of [2,3,5,7,11,17,31,63,125,216,343,512,1000]){const A=product(primes(y));if(y>=3){ck(le(F(1),mul(F(216*y),mul(A,mul(A,A)))),"elementary product bound");productChecks++}
 if(y>=125){ck(le(F(4),mul(F(y),A)),"threshold");const L=blockLower(2,y,A),bound=mul(F(2*y,24),mul(A,A));ck(le(bound,L),"norm lower");lowerChecks++;examples.push({y,A:str(A),blockLower:str(L),bound:str(bound),blockLowerApprox:Number(L[0]*1000000n/L[1])/1000000});}}
 for(const f of [()=>primes(1),()=>audit([{id:"x",status:"draft",depends:["x"]}]),()=>audit([{id:"x",status:"draft",depends:["y"]}]),()=>audit([{id:"x",status:"open",depends:[]},{id:"x",status:"draft",depends:[]}])]){try{f()}catch(e){rejections++;continue}throw Error("accepted invalid input")}
 return {directChecks,jumpChecks,spanChecks,blockChecks,productChecks,lowerChecks,rejections,examples};
 }
 return {selfTest,audit,F,product,primes,blockLower};
}
if(typeof module!=='undefined'){module.exports=research050();if(require.main===module)console.log(JSON.stringify(module.exports.selfTest(),null,2));}
