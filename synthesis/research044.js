// Research 044: exact finite regressions only; analytic bounds are in research/044.
function research044(){
 const abs=n=>n<0n?-n:n;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const zero=F(0),one=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),sq=a=>mul(a,a),sum=a=>a.reduce(add,zero),cmp=(a,b)=>{const x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};
 const check=(b,m)=>{if(!b)throw Error(m)},eq=(a,b,m)=>check(cmp(a,b)===0,m),show=a=>`${a[0]}/${a[1]}`;
 function mu(n){let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s}
 function divs(n){return Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0)}
 function jordan(L){const J=Array.from({length:L+1},(_,i)=>BigInt(i)**2n);for(let d=1;d<=L;d++)for(let k=2*d;k<=L;k+=d)J[k]-=J[d];return J}
 const coeff=(c,k)=>c[k]??zero;
 function normalization(c){return sum(c.slice(2).map((a,i)=>mul(a,F(1,i+2))))}
 function residual(c,n){return sub(one,sum(c.slice(2).map((a,i)=>mul(a,F(n%(i+2),i+2)))))}
 function coords(c){const L=c.length-1;return Array.from({length:L+1},(_,d)=>{if(d<2)return zero;let z=zero;for(let k=d;k<=L;k+=d)z=add(z,mul(c[k],F(1,k)));return z})}
 function variance(c){const z=coords(c),J=jordan(c.length-1);return sum(z.slice(2).map((v,i)=>mul(F(J[i+2],12),sq(v))))}
 function basis(d,n){return divs(d).reduce((a,k)=>a+mu(d/k)*(n%k),0)}
 function ramanujan(d,n){return divs(d).filter(k=>n%k===0).reduce((a,k)=>a+k*mu(d/k),0)}
 function gcdBudget(X){let D=zero;for(let k=2;k<=X;k++)if(mu(k))for(let l=2;l<=X;l++)if(mu(l)){const g=gcd(BigInt(k),BigInt(l));D=add(D,F(g*g,BigInt(k)*BigInt(l)))}return D}
 function certificate(c,X){
  check(Number.isSafeInteger(X)&&X>=2,"X>=2");eq(normalization(c),one,"normalization required");
  const r=Array.from({length:X+1},(_,n)=>n?residual(c,n):zero),V=variance(c),E=sum(r.slice(1).map((a,i)=>mul(sq(a),F(1,(i+1)*(i+2)))));
  let S=zero,Q=0,A=zero;
  for(let k=2;k<=X;k++){S=add(S,mul(F(-mu(k)),coeff(c,k)));Q+=mu(k)**2;A=add(A,mul(sq(sub(r[k],r[k-1])),F(1,k*k)))}
  const D=gcdBudget(X);
  check(cmp(D,F(5*X))<=0,"gcd budget");
  check(cmp(sq(S),mul(F(100,3),mul(V,D)))<=0,"GCD Gram bound");
  check(cmp(A,mul(F(5),E))<=0,"difference norm");
  check(cmp(sq(sub(F(Q),S)),mul(F(X**3),A))<=0,"squarefree coefficient discrepancy");
  check(cmp(F(Q*Q),add(mul(F(1000*X,3),V),mul(F(10*X**3),E)))<=0,"squarefree tradeoff");
  const lower=mul(F(3,1000*X),sub(F(Q*Q),mul(F(10*X**3),E)));
  return {Q,S,V,E,D,lower:cmp(lower,zero)>0?lower:zero,r};
 }
 function selfTest(){
  let ramanujanChecks=0,basisChecks=0,inverseChecks=0,certificates=0,exactPrefixes=0,rejections=0;
  for(let d=2;d<=45;d++)for(let n=1;n<=80;n++){check(basis(d,n)-basis(d,n-1)===-ramanujan(d,n),"Ramanujan difference");ramanujanChecks++}
  for(let L=2;L<=16;L++)for(let seed=1;seed<=4;seed++){
   const c=Array(L+1).fill(zero);for(let k=3;k<=L;k++)c[k]=F((k*seed+3)%11-5,k+seed);c[2]=mul(F(2),sub(one,normalization(c)));
   const z=coords(c);
   for(let n=1;n<=30;n++){eq(sub(one,residual(c,n)),sum(z.slice(2).map((a,i)=>mul(a,F(basis(i+2,n))))),"Jordan basis");basisChecks++}
   for(const X of [5,12,25,40]){
    const C=certificate(c,X);certificates++;
    for(let k=2;k<=X;k++){const q=sum(divs(k).filter(d=>d>=2).map(d=>mul(F(mu(k/d)),sub(C.r[d],C.r[d-1]))));eq(add(coeff(c,k),F(mu(k))),q,"jump inverse");inverseChecks++}
   }
  }
  const rows=[];
  for(const X of [8,16,32,64,128]){
   const c=Array(X+2).fill(zero);for(let k=2;k<=X;k++)c[k]=F(-mu(k));c[X+1]=mul(F(X+1),sub(one,normalization(c)));
   const C=certificate(c,X);eq(C.E,zero,"exact prefix");eq(C.S,F(C.Q),"exact squarefree sum");exactPrefixes++;
   rows.push({X,Q:C.Q,V:show(C.V),Vlower:show(C.lower),V_decimal:Number(C.V[0]*1000000n/C.V[1])/1e6,Vlower_decimal:Number(C.lower[0]*1000000n/C.lower[1])/1e6});
  }
  try{certificate([zero,zero,one],4)}catch(e){if(e.message!=="normalization required")throw e;rejections++}
  check(rejections===1,"normalization reject");
  const t=F(9,500),density=F(3,5),constant=mul(F(3,1000),mul(t,sub(sq(density),mul(F(10),t))));
  eq(constant,F(243,25000000),"rational rate constant");
  return {ramanujanChecks,basisChecks,inverseChecks,certificates,exactPrefixes,rejections,constant:show(constant),rows};
 }
 return {selfTest,certificate,basis,ramanujan};
}
if(typeof module!=='undefined'){const R=research044();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
