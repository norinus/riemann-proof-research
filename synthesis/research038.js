// Research 038: exact finite-prefix inverse and certified weak greedy selection.
function research038(L){
  const {F,add,sub,mul,div,cmp,num,residual,hnum,normBounds,moments,change}=L;
  const zero=F(0n),one=F(1n);
  const abs=x=>x[0]<0n?F(-x[0],x[1]):x;
  const max=(a,b)=>cmp(a,b)>=0?a:b;
  const min=(a,b)=>cmp(a,b)<=0?a:b;
  const sq=x=>mul(x,x);
  const sum=xs=>xs.reduce(add,zero);
  const check=(b,msg)=>{if(!b)throw Error(msg)};
  function mu(n){let s=1n;for(let p=2n;p*p<=n;p++)if(n%p===0n){n/=p;s=-s;if(n%p===0n)return 0n}return n>1n?-s:s}
  function H(n){let h=zero;for(let i=1n;i<=n;i++)h=add(h,F(1n,i));return h}
  function inverse(v,k){
    let out=zero;
    for(let d=2n;d<=k;d++){
      let a=zero;
      for(let m=1n;m*d<=k;m++)a=add(a,F(mu(m),m));
      out=add(out,mul(div(sub(v(d),v(d-1n)),F(d)),a));
    }
    return mul(F(-k),out);
  }
  const constant=N=>mul(F(15n*N*(N+1n)),add(H(N),F(2n)));
  function score(k,M,r){
    const {B,D}=moments(k,M,r);
    const edge=cmp(B[0],zero)>0?B[0]:cmp(B[1],zero)<0?B[1]:zero;
    const dlow=max(D[0],F(1n,k*(k+1n)));
    check(cmp(dlow,D[1])<=0,"inconsistent D enclosure");
    return {k,t:div(edge,D[1]),lo:div(sq(edge),D[1]),hi:div(sq(max(abs(B[0]),abs(B[1]))),dlow)};
  }
  function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
  function residualBound(coeffs,r,periodLimit=4096n){
    let p=1n;
    for(const [k] of coeffs){p=p*k/gcd(p,k);if(p>periodLimit)return F(r.bound,r.den)}
    let R=0n;for(let n=1n;n<=p;n++){const a=r.numerator(n);const z=a<0n?-a:a;if(z>R)R=z}
    return F(R,r.den);
  }
  // A finite budget can return unresolved. Never infer stationarity from zero lower bounds.
  function choose(coeffs,K,M,global=true){
    const r=residual(coeffs);
    const R=residualBound(coeffs,r);
    let best=null,upper=global?div(sq(R),F(K+1n)):zero;
    for(let k=2n;k<=K;k++){
      const c=score(k,M,r);
      upper=max(upper,c.hi);
      if(best===null||cmp(c.lo,best.lo)>0)best=c;
    }
    check(best!==null,"K >= 2");
    const certified=cmp(best.lo,zero)>0&&cmp(mul(F(2n),best.lo),upper)>=0;
    return {best,upper,certified,scope:global?"all":"finite"};
  }
  function update(coeffs,c){
    const a=c.t;
    const b=mul(F(-(c.k+1n),c.k),a);
    return [...coeffs,[c.k,a[0],a[1]],[c.k+1n,b[0],b[1]]];
  }
  function selfTest(){
    let inversions=0,bounds=0;
    for(let N=2n;N<=18n;N++)for(let seed=0n;seed<5n;seed++){
      const ts=[];for(let k=2n;k<=N;k++)ts.push([k,F((k*k+seed*7n)%17n-8n,k+seed+1n)]);
      const v=n=>sum(ts.map(([k,t])=>mul(t,F(hnum(k,n),k))));
      let E=zero;for(let n=1n;n<=N;n++)E=add(E,div(sq(v(n)),F(n*(n+1n))));
      let diag=zero;
      for(const [k,t] of ts){
        check(cmp(inverse(v,k),t)===0,"inverse");inversions++;
        check(cmp(sq(t),mul(F(30n*k**3n),E))<=0,"individual lower bound");
        diag=add(diag,mul(sq(t),normBounds(k)[1]));
      }
      check(cmp(diag,mul(constant(N),E))<=0,"normalized Gram lower bound");bounds++;
    }
    const base=[[2n,2n,1n]];
    const global=choose(base,12n,4096n,true);
    check(global.certified,"global weak choice");
    const unresolved=choose(base,2n,1n,true);
    check(!unresolved.certified,"insufficient budget not proof of stationarity");
    const rows=[];
    let coeffs=base;
    for(let j=0;j<4;j++){
      const pick=choose(coeffs,8n,4096n,false);
      check(pick.certified,"finite weak choice");
      const delta=change(pick.best.k,20000n,residual(coeffs),pick.best.t);
      check(cmp(delta[1],zero)<0,"independent infinite energy decrease");
      rows.push({k:Number(pick.best.k),t:num(pick.best.t),guaranteed:num(pick.best.lo),delta:delta.map(num)});
      coeffs=update(coeffs,pick.best);
    }
    return {inversions,bounds,global:{k:Number(global.best.k),lo:num(global.best.lo),upper:num(global.upper)},unresolved:!unresolved.certified,sequential:rows};
  }
  return {inverse,constant,score,choose,update,selfTest};
}
if(typeof module!=='undefined'){const R=research038(require('./research037.js'));module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
