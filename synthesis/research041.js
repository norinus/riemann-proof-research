// Research 041: exact integer normal equations and uniform truncation gap.
function research041(){
  const abs=a=>a<0n?-a:a;
  function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
  const lcm=(a,b)=>a/gcd(a,b)*b;
  function F(a,b=1n){if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
  const Z=F(0n), O=F(1n);
  const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),cmp=(a,b)=>{const c=a[0]*b[1]-b[0]*a[1];return c<0n?-1:c>0n?1:0},max=(a,b)=>cmp(a,b)>=0?a:b,min=(a,b)=>cmp(a,b)<=0?a:b,mag=a=>F(abs(a[0]),a[1]);
  const check=(v,m)=>{if(!v)throw Error(m)};
  const w=n=>F(1n,BigInt(n)*(BigInt(n)+1n));
  const r0=n=>F(BigInt(1-n%2)), m=(k,n)=>BigInt(n%k-n%(k+1));
  const sum=a=>a.reduce(add,Z);
  const C=N=>5n*BigInt(N+1)**2n*BigInt(N);
  function bareiss(A){
    const a=A.map(row=>row.slice()),d=a.length;
    let prev=1n,maxBits=0,divisions=0;
    for(let i=0;i<d-1;i++){
      const pivot=a[i][i];check(pivot>0n,"SPD leading pivot");
      for(let j=i+1;j<d;j++){
        for(let k=i+1;k<=d;k++){const z=pivot*a[j][k]-a[j][i]*a[i][k];check(z%prev===0n,"non-exact Bareiss division");a[j][k]=z/prev;maxBits=Math.max(maxBits,abs(a[j][k]).toString(2).length);divisions++}
        a[j][i]=0n;
      }
      prev=pivot;
    }
    const x=Array(d).fill(Z);
    for(let i=d-1;i>=0;i--){check(a[i][i]>0n,"positive pivot");let b=F(a[i][d]);for(let j=i+1;j<d;j++)b=sub(b,mul(F(a[i][j]),x[j]));x[i]=div(b,F(a[i][i]))}
    return {x,divisions,maxBits};
  }
  function solve(N,M){
    check(Number.isSafeInteger(N)&&Number.isSafeInteger(M)&&N>=2&&M>=N+1,"M>=N+1");
    const d=N-1;let D=1n;for(let n=1;n<=M;n++)D=lcm(D,BigInt(n)*(BigInt(n)+1n));
    const A=Array.from({length:d},()=>Array(d+1).fill(0n));
    for(let n=1;n<=M;n++){const W=D/(BigInt(n)*(BigInt(n)+1n)),v=Array.from({length:d},(_,i)=>m(i+2,n));for(let i=0;i<d;i++){A[i][d]+=W*BigInt(1-n%2)*v[i];for(let j=0;j<=i;j++)A[i][j]+=W*v[i]*v[j]}}
    for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)A[i][j]=A[j][i];
    const a=bareiss(A);
    for(let i=0;i<d;i++)check(cmp(sum(a.x.map((x,j)=>mul(F(A[i][j]),x))),F(A[i][d]))===0,"normal equation");
    return {...a,D,normalChecks:d};
  }
  const val=(x,n)=>sum(x.map((a,i)=>mul(a,F(m(i+2,n)))));
  const residual=(x,n)=>sub(r0(n),val(x,n));
  const energy=(fn,from,to)=>{let s=Z;for(let n=from;n<=to;n++)s=add(s,mul(w(n),sq(fn(n))));return s};
  function coefficientBudget(x){
    const N=x.length+1,cs=[];
    for(let k=2;k<=N+1;k++)cs.push(mul(F(BigInt(k)),sub(k<=N?x[k-2]:Z,k>2?x[k-3]:Z)));
    return {cs,budget:sum(cs.map(mag))};
  }
  function mu(n){let s=1n;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0n}return n>1?-s:s}
  function recovered(x,k){let z=Z;for(let d=2;d<=k;d++)if(k%d===0)z=sub(z,mul(F(mu(k/d)),sub(val(x,d),val(x,d-1))));return z}
  // Full-period bound deliberately limited to small N; no large-LCM claim.
  function tail(x,M){
    const N=x.length+1;let p=1n,D=1n;for(let k=2;k<=N+1;k++)p=lcm(p,BigInt(k));
    check(p<=100000n,"period budget");for(const a of x)D=lcm(D,a[1]);
    const y=x.map(a=>a[0]*(D/a[1])),q=[];
    for(let j=1;j<=Number(p);j++){const n=M+j;let z=D*BigInt(1-n%2);for(let i=0;i<y.length;i++)z-=y[i]*m(i+2,n);q.push(z*z)}
    const total=q.reduce((s,v)=>s+v,0n);let s=0n,lo=0n,hi=0n;
    for(const v of q){s+=p*v-total;if(s<lo)lo=s;if(s>hi)hi=s}
    check(s===0n,"centered period");
    const a=F(total,p*D*D*BigInt(M+1)),b=F(1n,p*D*D*BigInt(M+1)*BigInt(M+2));
    return [max(Z,add(a,mul(F(lo),b))),add(a,mul(F(hi),b))];
  }
  function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
  function primeLower(N,limit){let s=Z,count=0;for(let p=N+2;p<=limit;p++)if(prime(p)){s=add(s,F(1n,2n*BigInt(p)**2n));count++}return {s,count}}
  function cert(x,M){
    const N=x.length+1;
    check(Number.isSafeInteger(M)&&N>=2&&M>=N+1,"M>=N+1");
    // The gap theorem is restricted to exact prefix stationary candidates.
    for(let k=2;k<=N;k++){
      let g=Z;for(let n=1;n<=M;n++)g=add(g,mul(w(n),mul(residual(x,n),F(m(k,n)))));
      check(cmp(g,Z)===0,"nonstationary prefix: no certificate");
    }
    const P=energy(n=>residual(x,n),1,M),T=tail(x,M),alpha=F(C(N),BigInt(M+1)),gap=mul(alpha,T[1]),EL=add(P,T[0]),EU=add(P,T[1]),pr=primeLower(N,2*M);
    return {P,T,EL,EU,gap,lower:max(pr.s,max(P,sub(EL,gap))),upper:EU};
  }
  const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
  function decimal(a,up=false){const S=10n**12n,z=up?-floor(-a[0]*S,a[1]):floor(a[0]*S,a[1]);return (z<0n?"-":"")+(abs(z)/S)+"."+(abs(z)%S).toString().padStart(12,"0")}
  function selfTest(){
    let inverseChecks=0,budgetChecks=0,primeChecks=0,normalChecks=0,bareissDivisions=0,tailChecks=0,perturbChecks=0;
    const rows=[];
    for(const N of [2,3,4,6,8])for(let seed=1;seed<=4;seed++){
      const x=Array.from({length:N-1},(_,i)=>F(BigInt((i+2)*seed%9-4),BigInt(i+seed+1)));
      const {cs,budget}=coefficientBudget(x),M=N+1,ev=energy(n=>val(x,n),1,M);
      for(let k=2;k<=N+1;k++){check(cmp(cs[k-2],recovered(x,k))===0,"Mobius inverse");inverseChecks++}
      check(cmp(sq(budget),mul(F(C(N)),ev))<=0,"uniform coefficient budget");
      let derivative=Z;for(let d=2;d<=N+1;d++)derivative=add(derivative,sq(div(sub(val(x,d),val(x,d-1)),F(BigInt(d)))));
      check(cmp(derivative,mul(F(5n),ev))<=0,"derivative bound");
      budgetChecks++;
      for(let p=N+2;p<=100;p++)if(prime(p)){const a=residual(x,p-1),b=residual(x,p);check(cmp(sub(b,a),F(-1n))===0,"prime jump");check(cmp(add(mul(w(p-1),sq(a)),mul(w(p),sq(b))),F(1n,2n*BigInt(p)**2n))>=0,"prime pair");primeChecks++}
    }
    for(const [N,M] of [[2,32],[3,64],[4,64],[4,256],[6,128],[8,256]]){
      const a=solve(N,M),x=a.x;normalChecks+=a.normalChecks;bareissDivisions+=a.divisions;
      const c=cert(x,M),b=tail(x,M+17),exact=energy(n=>residual(x,n),M+1,M+17);
      check(cmp(c.T[0],add(exact,b[1]))<=0&&cmp(add(exact,b[0]),c.T[1])<=0,"tail phase overlap");tailChecks++;
      for(let i=0;i<x.length;i++){
        const delta=F(1n,11n),y=x.map((v,j)=>j===i?add(v,delta):v);
        const py=energy(n=>residual(y,n),1,M),dv=energy(n=>mul(delta,F(m(i+2,n))),1,M);
        check(cmp(py,add(c.P,dv))===0,"exact Pythagorean normal equation");
        const by=tail(y,M);check(cmp(c.lower,add(py,by[1]))<=0,"distance certificate versus perturbation");perturbChecks++;
      }
      check(cmp(c.lower,c.upper)<=0,"certificate ordering");
      const bound=F(4n*C(N)**2n,BigInt(M+1)**2n);
      check(cmp(c.gap,bound)<=0,"uniform gap");
      rows.push({N,M,prefix:decimal(c.P),tailUpper:decimal(c.T[1],true),lower:decimal(c.lower),upper:decimal(c.upper,true),adaptiveGap:decimal(c.gap,true),normalChecks:a.normalChecks,integerDivisions:a.divisions,maxIntermediateBits:a.maxBits,x:x.map(a=>a.map(String))});
    }
    // Explicit failure: exact prefix zero does not imply full error zero.
    const x=[F(-1n,2n)];
    check([1,2].every(n=>cmp(residual(x,n),Z)===0),"perfect prefix counterexample");
    check(cmp(residual(x,3),F(1n,2n))===0,"nonzero next residual");
    let rejected=false;
    try{cert(x,32)}catch(e){rejected=String(e).includes("nonstationary prefix")}
    check(rejected,"nonstationary candidate must be rejected");
    // General prime-pair obstruction applies even when a prefix can be interpolated.
    const pr=primeLower(8,100);
    check(cmp(pr.s,Z)>0,"positive finite prime lower");
    return {inverseChecks,budgetChecks,primeChecks,normalChecks,bareissDivisions,tailChecks,perturbChecks,nonstationaryRejected:rejected,primeLowerN8to100:decimal(pr.s),rows};
  }
  return {solve,cert,selfTest};
}
if(typeof module!=='undefined'){const R=research041();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
