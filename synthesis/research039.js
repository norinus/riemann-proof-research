// Research 039. Exact rational certificate; floating-point search is untrusted.
function research039(){
 const abs=a=>a<0n?-a:a;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 const lcm=(a,b)=>a/gcd(a,b)*b;
 function F(a,b=1n){if(b===0n)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
 const neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
 const cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};
 const max=(a,b)=>cmp(a,b)>=0?a:b,min=(a,b)=>cmp(a,b)<=0?a:b;
 const mag=a=>F(abs(a[0]),a[1]),sq=a=>mul(a,a),zero=F(0n);
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 const check=(b,m)=>{if(!b)throw Error(m)};
 // Exact outward decimal display, including large rational numerators.
 function decimal(a,upper=false,places=12){const s=10n**BigInt(places);const x=(upper?ceil:floor)(a[0]*s,a[1]);const v=abs(x);return (x<0n?"-":"")+(v/s)+"."+(v%s).toString().padStart(places,"0")}
 function acc(bits){check(Number.isSafeInteger(bits)&&bits>=1,"bits");const S=1n<<BigInt(bits);let lo=0n,hi=0n;return {push(a,b){lo+=floor(S*a,b);hi+=ceil(S*a,b)},get(){return [F(lo,S),F(hi,S)]}}}
 const hn=(k,n)=>n%k-n%(k+1n);
 // Heuristic prefix least squares; never trusted for a certificate.
 function suggest(N,M,bits=32){
   check(Number.isSafeInteger(N)&&N>=2&&Number.isSafeInteger(M)&&M>=N&&bits<=48&&bits>=1,"range");
   const d=N-1,A=Array.from({length:d},()=>Array(d+1).fill(0));
   for(let n=2;n<=M;n++){const w=1/(n*(n+1)),r=1-n%2,h=Array.from({length:d},(_,i)=>((n%(i+2))-(n%(i+3)))/(i+2));
     for(let i=0;i<d;i++){for(let j=0;j<=i;j++)A[i][j]+=w*h[i]*h[j];A[i][d]+=w*r*h[i]}}
   for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)A[i][j]=A[j][i];
   for(let i=0;i<d;i++){
     let p=i;for(let j=i+1;j<d;j++)if(Math.abs(A[j][i])>Math.abs(A[p][i]))p=j;
     [A[i],A[p]]=[A[p],A[i]];check(Math.abs(A[i][i])>0,"singular heuristic");
     const v=A[i][i];for(let j=i;j<=d;j++)A[i][j]/=v;
     for(let k=0;k<d;k++)if(k!==i){const f=A[k][i];for(let j=i;j<=d;j++)A[k][j]-=f*A[i][j]}
   }
   const scale=1n<<BigInt(bits);
   return A.map(row=>F(BigInt(Math.round(row[d]*Number(scale))),scale));
 }
 function residual(ts){
   let den=1n;for(let i=0;i<ts.length;i++)den=lcm(den,BigInt(i+2)*ts[i][1]);
   const a=Array(ts.length+3).fill(0n);a[2]=den;
   ts.forEach((t,i)=>{const k=i+2,u=t[0]*(den/(BigInt(k)*t[1]));a[k]+=u;a[k+1]-=u});
   return {den,a,num:n=>den-a.reduce((s,v,k)=>k>=2?s+v*(n%BigInt(k)):s,0n)}
 }
 // Exact periodic centered-prefix extrema, using period p for each component.
 function periodic(p,M,fn){
   let total=0n;for(let j=1n;j<=p;j++)total+=fn(M+j);
   let s=0n,lo=0n,hi=0n;
   for(let j=1n;j<=p;j++){s+=p*fn(M+j)-total;if(s<lo)lo=s;if(s>hi)hi=s}
   check(s===0n,"period does not close");return [F(total,p),F(lo,p),F(hi,p)]
 }
 function tail(r,M){
   let A=F(r.den*r.den),L=zero,U=zero,components=0;
   const take=(p,fn)=>{const z=periodic(p,M,fn);A=add(A,z[0]);L=add(L,z[1]);U=add(U,z[2]);components++};
   for(let i=2;i<r.a.length;i++){const a=r.a[i],I=BigInt(i);if(!a)continue;
     take(I,n=>{const v=a*(n%I);return v*v-2n*r.den*v});
     for(let j=i+1;j<r.a.length;j++){const b=r.a[j],J=BigInt(j);if(b)take(lcm(I,J),n=>2n*a*b*(n%I)*(n%J))}
   }
   const d=r.den*r.den;
   const base=mul(A,F(1n,d*(M+1n))),fac=F(1n,d*(M+1n)*(M+2n));
   const lo=max(zero,add(base,mul(L,fac))),hi=add(base,mul(U,fac));
   check(cmp(lo,hi)<=0,"tail interval");return {lo,hi,components}
 }
 function mu(n){let s=1n;for(let p=2n;p*p<=n;p++)if(n%p===0n){n/=p;s=-s;if(n%p===0n)return 0n}return n>1n?-s:s}
 function b(k,d){let x=zero;for(let m=1n;m*d<=k;m++)x=add(x,F(mu(m),m));return mul(F(k,d),x)}
 // u_k = sum_j A_kj v(j), for v=sum u_k h_k, v(1)=0.
 function inverseEntry(k,j){return sub(b(k,j+1n),b(k,j))}
 function prefix(ts,M,bits){
   const N=ts.length+1;check(N>=2&&M>=N,"M >= N >= 2");const r=residual(ts),P=acc(bits),G=ts.map(()=>acc(bits));
   for(let n=1n;n<=BigInt(M);n++){const z=r.num(n),w=n*(n+1n);P.push(z*z,r.den*r.den*w);
     for(let i=0;i<G.length;i++){const k=BigInt(i+2);G[i].push(z*hn(k,n),r.den*k*w)}}
   return {r,P:P.get(),G:G.map(a=>a.get())}
 }
 function bracket(ts,M,bits=72){
   const {r,P,G}=prefix(ts,M,bits),N=ts.length+1;
   let penalty=zero;
   for(let j=2n;j<=BigInt(N);j++){let lo=zero,hi=zero;
     for(let k=j;k<=BigInt(N);k++){const a=inverseEntry(k,j),v=G[Number(k)-2];const x=mul(a,v[0]),y=mul(a,v[1]);lo=add(lo,min(x,y));hi=add(hi,max(x,y))}
     penalty=add(penalty,mul(F(j*(j+1n)),sq(max(mag(lo),mag(hi)))));
   }
   const T=tail(r,BigInt(M));const lower=max(zero,sub(P[0],penalty)),upper=add(P[1],T.hi);
   check(cmp(lower,upper)<=0,"distance enclosure");
   return {lower,upper,energyLo:add(P[0],T.lo),penalty,tailWidth:sub(T.hi,T.lo),components:T.components}
 }
 function overlap(a,b){return cmp(a.lower,b.upper)<=0&&cmp(b.lower,a.upper)<=0}
 function selfTest(){
   let inversions=0,precision=0,perturb=0;
   for(let N=2;N<=12;N++){
     const u=Array.from({length:N-1},(_,i)=>F(BigInt((i*7+N)%11-5),BigInt(i+3)));
     const v=j=>u.reduce((s,x,i)=>add(s,mul(x,F(hn(BigInt(i+2),j),BigInt(i+2)))),zero);
     for(let k=2n;k<=BigInt(N);k++){let a=zero;for(let j=2n;j<=k;j++)a=add(a,mul(inverseEntry(k,j),v(j)));check(cmp(a,u[Number(k)-2])===0,"inverse matrix");inversions++}
   }
   for(const N of [2,4,8]){
     const t=suggest(N,256,24),a=bracket(t,256,24),b=bracket(t,256,72),c=bracket(t,512,72);
     check(cmp(a.lower,b.lower)<=0&&cmp(b.upper,a.upper)<=0,"precision nesting");check(overlap(b,c),"cutoff consistency");precision+=2;
     // Direct periodic residual cross-check independent of pair decomposition.
     const r=residual(t);let p=1n;for(let i=2;i<r.a.length;i++)if(r.a[i])p=lcm(p,BigInt(i));
     const z=periodic(p,256n,n=>r.num(n)**2n),fac=F(1n,r.den**2n*257n*258n),base=mul(z[0],F(1n,r.den**2n*257n));
     const T=tail(r,256n);check(cmp(T.lo,add(base,mul(z[1],fac)))<=0&&cmp(add(base,mul(z[2],fac)),T.hi)<=0,"pair tail vs full period");
     for(let i=0;i<t.length;i++){const w=t.map((x,j)=>i===j?add(x,F(1n,7n)):x),p=prefix(w,256,72).P;check(cmp(b.lower,p[1])<=0,"perturbed prefix lower");perturb++}
   }
   const rows=[];
   for(const [N,M] of [[4,2048],[8,4096],[16,8192],[32,8192]]){
     const t=suggest(N,M),b=bracket(t,M,72);
     rows.push({N,M,lower:decimal(b.lower),upper:decimal(b.upper,true),trialEnergyLower:decimal(b.energyLo),penaltyUpper:decimal(b.penalty,true),tailWidthUpper:decimal(b.tailWidth,true),components:b.components,coefficients:t.map(x=>x.map(String))});
   }
   return {inversions,precision,perturb,fullPeriodChecks:3,rows}
 }
 return {F,suggest,bracket,selfTest}
}
if(typeof module!=='undefined'){const R=research039();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
