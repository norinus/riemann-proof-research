// Research 043: prime coefficient Bessel inequality and periodic variance obstruction.
function research043(){
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
  function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
  const zero=F(0),one=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),sum=a=>a.reduce(add,zero),cmp=(a,b)=>{const z=a[0]*b[1]-b[0]*a[1];return z<0n?-1:z>0n?1:0};
  const check=(b,m)=>{if(!b)throw Error(m)},eq=(a,b,m)=>check(cmp(a,b)===0,m),show=a=>`${a[0]}/${a[1]}`,decimal=a=>Number(a[0]*10n**12n/a[1])/1e12;
  function mu(n){let s=1n;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0n}return n>1?-s:s}
  function primes(X){check(Number.isSafeInteger(X)&&X>=2,"X>=2");const p=[];for(let n=2;n<=X;n++)if(!p.some(k=>k*k<=n&&n%k===0))p.push(n);return p}
  function jordan(L){const J=Array.from({length:L+1},(_,i)=>BigInt(i)**2n);for(let d=1;d<=L;d++)for(let k=2*d;k<=L;k+=d)J[k]-=J[d];return J}
  function variance(c){const L=c.length-1,J=jordan(L);let V=zero;for(let d=2;d<=L;d++){let z=zero;for(let k=d;k<=L;k+=d)z=add(z,div(c[k],F(k)));V=add(V,mul(F(J[d],12),sq(z)))}return V}
  const coeff=(c,p)=>c[p]??zero;
  function r(c,n){return sub(one,sum(c.slice(2).map((a,i)=>mul(a,F(n%(i+2),i+2)))))}
  function normalization(c){return sum(c.slice(2).map((a,i)=>div(a,F(i+2))))}
  function prefix(c,X){let e=zero;for(let n=1;n<=X;n++)e=add(e,div(sq(r(c,n)),F(BigInt(n)*BigInt(n+1))));return e}
  // Exact rational lower bound on periodic variance using zeta(2)<5/3.
  // The rank-one Gram formula is proved in research/043; finite tests are not its proof.
  function primeCertificate(c,X){
    eq(normalization(c),one,"normalization required");
    const P=primes(X).filter(p=>p!==2),q=P.length;
    const cp=P.map(p=>coeff(c,p)),U=sum(P.map(p=>F(1,BigInt(p)**2n))),b=sum(P.map((p,i)=>div(cp[i],F(p)))),s=sum(cp.map(sq));
    const Vlower=div(sub(s,div(sq(b),add(one,U))),F(20));
    const Elower=sum(P.map((p,i)=>div(sq(sub(cp[i],one)),F(2n*BigInt(p)**2n))));
    return {q,Vlower,Elower,primeSquares:s};
  }
  // Cap V<=cap forces this weighted error lower bound, for every support size.
  function capLower(X,cap){
    check(cmp(cap,zero)>=0,"nonnegative variance cap");
    const q=primes(X).length-1;
    const a=div(sub(F(q),mul(F(200,3),cap)),F(4n*BigInt(X)**2n));
    return cmp(a,zero)>0?a:zero;
  }
  // Verify exact finite Euler-product Gram formula for primes in a finite set.
  // d ranges over prime powers with exponents 0,1,2; zero contributions omitted.
  function finiteGram(P,p,q){
    let result=zero;
    function visit(i,d,J,mp,mq){
      if(i===P.length){if(mp!==0n&&mq!==0n)result=add(result,F(BigInt(p*q)*mp*mq,J));return}
      const t=P[i],T=BigInt(t);
      for(let e=0;e<=2;e++){
        const ep=e-(t===p?1:0),eqv=e-(t===q?1:0);
        if(ep<0||ep>1||eqv<0||eqv>1)continue;
        const j=e===0?1n:(T*T-1n)*T**BigInt(2*(e-1));
        visit(i+1,d*T**BigInt(e),J*j,mp*(ep===1?-1n:1n),mq*(eqv===1?-1n:1n));
      }
    }
    visit(0,1n,1n,1n,1n);return result;
  }
  function selfTest(){
    let gram=0,coeffChecks=0,jump=0,pair=0,trade=0,capChecks=0,normalizationRejections=0;
    for(const Y of [3,5,7,11,13,17,19]){
      const P=primes(Y),Z=P.reduce((a,p)=>mul(a,F(BigInt(p)**2n,BigInt(p)**2n-1n)),one);
      for(const p of P)for(const q of P){
        const expected=mul(Z,add(F(p===q?1:0),F(1,BigInt(p*q))));
        eq(finiteGram(P,p,q),expected,"finite Euler Gram");gram++;
      }
    }
    const zetaUpper=add(sum([1,2,3,4,5].map(n=>F(1,n*n))),F(1,5));
    check(cmp(zetaUpper,F(5,3))<0,"rational zeta upper");
    for(let L=2;L<=18;L++)for(let seed=1;seed<=5;seed++){
      const c=Array(L+1).fill(zero);for(let k=3;k<=L;k++)c[k]=F((k*seed+3)%11-5,k+seed);
      c[2]=mul(F(2),sub(one,normalization(c)));eq(normalization(c),one,"normalized");
      const V=variance(c);
      for(const X of [5,11,23,37]){
        const C=primeCertificate(c,X),E=prefix(c,X);
        check(cmp(V,C.Vlower)>=0,"rank one lower");
        check(cmp(C.primeSquares,mul(F(100,3),V))<=0,"prime Bessel bound");coeffChecks+=2;
        for(const p of primes(X).filter(p=>p!==2)){
          eq(sub(r(c,p),r(c,p-1)),sub(coeff(c,p),one),"prime jump");jump++;
          const point=add(div(sq(r(c,p-1)),F((p-1)*p)),div(sq(r(c,p)),F(p*(p+1))));
          check(cmp(point,div(sq(sub(coeff(c,p),one)),F(2*p*p)))>=0,"weighted pair");pair++;
        }
        check(cmp(E,C.Elower)>=0,"disjoint pairs");
        check(cmp(F(C.q),add(mul(F(200,3),V),mul(F(4*X*X),E)))<=0,"tradeoff");trade++;
        check(cmp(E,capLower(X,V))>=0,"cap certificate");capChecks++;
      }
    }
    try{primeCertificate([zero,zero,one],7)}catch(e){if(e.message!=="normalization required")throw e;normalizationRejections++}
    eq(F(normalizationRejections),one,"reject invalid normalization");
    const rows=[];
    for(const K of [8,16,32,64,128,256]){
      // Only matches finite prefix; does not certify full error or RH.
      const L=K+1,c=Array(L+1).fill(zero);
      for(let k=2;k<=K;k++)c[k]=F(-mu(k));
      c[L]=mul(F(L),sub(one,normalization(c)));
      eq(prefix(c,K),zero,"exact finite interpolation");
      const C=primeCertificate(c,K),V=variance(c);
      check(cmp(V,C.Vlower)>=0,"interpolation variance certificate");
      rows.push({K,oddPrimeCount:C.q,varianceLower:decimal(C.Vlower),actualVariance:decimal(V)});
    }
    const cap=F(1,5),capX=97,capBound=capLower(capX,cap);
    eq(capBound,F(8,28227),"fixed cap exact lower");
    return {gram,coeffChecks,jump,pair,trade,capChecks,normalizationRejections,interpolationChecks:rows.length,zetaUpper:show(zetaUpper),capExample:{X:capX,cap:show(cap),lower:show(capBound),decimal:decimal(capBound)},rows};
  }
  return {F,variance,primeCertificate,capLower,selfTest};
}
if(typeof module!=='undefined'){const R=research043();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
