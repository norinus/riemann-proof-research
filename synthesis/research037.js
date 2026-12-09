// Research 037: exact outward-rounded integer certificates, no RH premise.
function library(){
  const S=10n**18n;
  const abs=x=>x<0n?-x:x;
  function gcd(a,b){a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a;}
  function F(a,b=1n){if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
  const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]);
  const neg=x=>[-x[0],x[1]];
  const sub=(x,y)=>add(x,neg(y));
  const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]);
  const div=(x,y)=>F(x[0]*y[1],x[1]*y[0]);
  const cmp=(x,y)=>{const d=x[0]*y[1]-y[0]*x[1];return d<0n?-1:d>0n?1:0};
  const min=(x,y)=>cmp(x,y)<=0?x:y;
  const max=(x,y)=>cmp(x,y)>=0?x:y;
  const num=x=>Number(x[0])/Number(x[1]);
  const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
  const ceil=(a,b)=>-floor(-a,b);
  function intervalAccumulator(){
    let lo=0n,hi=0n;
    return {push:(a,b)=>{lo+=floor(S*a,b);hi+=ceil(S*a,b)},result:()=>[F(lo,S),F(hi,S)]};
  }
  function residual(coeffs){
    let den=1n;
    for(const [k,a,b] of coeffs){if(k<2n||b<=0n)throw Error("invalid coefficient");const d=k*b;den=den*d/gcd(den,d);}
    const terms=coeffs.map(([k,a,b])=>[k,a*(den/(k*b))]);
    const bound=den+terms.reduce((s,[k,a])=>s+abs(a)*(k-1n),0n);
    return {den,bound,numerator:n=>den-terms.reduce((s,[k,a])=>s+a*(n%k),0n)};
  }
  const hnum=(k,n)=>n%k-n%(k+1n);
  function normBounds(k){
    if(k<2n)throw Error("k >= 2");
    let H=F(0n);
    for(let q=1n;q<=k;q++)H=add(H,F(1n,q));
    // k^2 D >= (k/(k+1))^2 (H_k - 2 + 2H_k/k).
    const lower=max(F(0n),mul(F(1n,(k+1n)**2n),sub(mul(F(k+2n,k),H),F(2n))));
    return [lower,div(add(H,F(2n)),F(k*k))];
  }
  function moments(k,M,r){
    if(k<2n||M<1n)throw Error("invalid range");
    const B=intervalAccumulator(),D=intervalAccumulator();
    for(let n=1n;n<=M;n++){
      const h=hnum(k,n),w=n*(n+1n);
      B.push(r.numerator(n)*h,r.den*k*w);D.push(h*h,k*k*w);
    }
    const [bl,bh]=B.result(),[dl,dh]=D.result();
    const bt=F(r.bound,r.den*(M+1n)),dt=F(1n,M+1n);
    const [nl,nh]=normBounds(k);
    return {B:[sub(bl,bt),add(bh,bt)],D:[max(dl,nl),min(add(dh,dt),nh)]};
  }
  function step(k,M,r){
    const {B,D}=moments(k,M,r),zero=F(0n);
    const edge=cmp(B[0],zero)>0?B[0]:cmp(B[1],zero)<0?B[1]:zero;
    if(cmp(edge,zero)===0)return {t:zero,improvement:zero,B,D};
    return {t:div(edge,D[1]),improvement:div(mul(edge,edge),D[1]),B,D};
  }
  function change(k,M,r,t){
    const A=intervalAccumulator();
    for(let n=1n;n<=M;n++){
      const x=F(r.numerator(n),r.den),h=F(hnum(k,n),k),v=mul(t,h);
      const d=sub(mul(v,v),mul(F(2n),mul(x,v)));
      A.push(d[0],d[1]*n*(n+1n));
    }
    const [lo,hi]=A.result(),ta=F(abs(t[0]),t[1]);
    const tail=div(add(mul(ta,ta),mul(F(2n),mul(ta,F(r.bound,r.den)))),F(M+1n));
    return [sub(lo,tail),add(hi,tail)];
  }
  return {F,add,sub,mul,div,cmp,num,residual,hnum,normBounds,moments,step,change};
}
function selfTest(L){
  const {F,cmp,num,residual,hnum,normBounds,moments,step,change}=L;
  const check=(b,m)=>{if(!b)throw Error(m)};
  let prefix=0,period=0,norm=0,certificate=0;
  const r=residual([[2n,2n,1n]]);
  for(let k=2n;k<=25n;k++){
    for(let n=1n;n<k;n++){check(hnum(k,n)===0n,"prefix");prefix++}
    check(hnum(k,k)===-k,"pivot");
    for(let q=1n;q<=k;q++)for(let s=0n;s<k;s++){
      const expected=s<q?q-k-1n:q;
      check(hnum(k,q*k+s)===expected,"period");period++;
    }
    const d=moments(k,2n*k*(k+1n),r).D;
    const b=normBounds(k);
    check(cmp(d[0],d[1])<=0&&cmp(d[0],b[0])>=0&&cmp(d[1],b[1])<=0,"norm interval");norm++;
  }
  const cases=[];
  for(const k of [2n,4n,6n,8n,10n,12n]){
    const a=step(k,4096n,r);
    check(cmp(a.improvement,F(0n))>0,"nonzero certificate");
    const delta=change(k,20000n,r,a.t);
    check(cmp(delta[1],F(0n))<0,"independent improvement check");
    cases.push({k:Number(k),t:num(a.t),guaranteedDecrease:num(a.improvement),verifiedChange:delta.map(num)});
    certificate++;
  }
  const failure=change(10n,40000n,r,F(-1n));
  check(cmp(failure[0],F(0n))>0,"forcing pivot can increase full error");
  return {prefix,period,norm,certificate,forcedPivotFailure:failure.map(num),cases};
}
if (typeof module !== 'undefined') module.exports = library();
if (typeof require !== 'undefined' && require.main === module) console.log(JSON.stringify(selfTest(library()), null, 2));
