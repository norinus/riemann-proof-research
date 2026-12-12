// Research 040: full-energy dual certificates; heuristic only for proposing rational coefficients.
function research040(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 const lcm=(a,b)=>a/gcd(a,b)*b;
 function F(a,b=1n){if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),sq=a=>mul(a,a),cmp=(a,b)=>{const c=a[0]*b[1]-b[0]*a[1];return c<0n?-1:c>0n?1:0};
 const zero=F(0n),max=(a,b)=>cmp(a,b)>=0?a:b,min=(a,b)=>cmp(a,b)<=0?a:b,mag=a=>F(abs(a[0]),a[1]);
 const plus=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],scale=(a,c)=>cmp(c,zero)>=0?a.map(x=>mul(x,c)):[mul(a[1],c),mul(a[0],c)];
 const check=(v,m)=>{if(!v)throw Error(m)};
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ceil=(a,b)=>-floor(-a,b);
 function decimal(a,up=false){const s=10n**15n,x=(up?ceil:floor)(a[0]*s,a[1]);return (x<0n?"-":"")+(abs(x)/s)+"."+(abs(x)%s).toString().padStart(15,"0")}
 function acc(bits){check(Number.isSafeInteger(bits)&&bits>0,"bits");const S=1n<<BigInt(bits);let lo=0n,hi=0n;return {push(a,b){lo+=floor(a*S,b);hi+=ceil(a*S,b)},get(){return [F(lo,S),F(hi,S)]}}}
 // Twice Abel summation: phase n=M, u(0)=-sum s/p^2, v(0)=0.
 function phase(p,M,fn){
   let total=0n;const x=[];for(let j=1n;j<=p;j++){const v=fn(M+j);x.push(v);total+=v}
   let s=0n,S=0n;const pref=[];for(const v of x){s+=p*v-total;pref.push(s);S+=s}
   check(s===0n,"first cycle");let V=0n,lo=0n,hi=0n;
   for(const v of pref){V+=p*v-S;if(V<lo)lo=V;if(V>hi)hi=V}
   check(V===0n,"second cycle");
   const center=add(F(total,p*(M+1n)),F(S,p*p*(M+1n)*(M+2n)));
   const fac=F(2n,p*p*(M+1n)*(M+2n)*(M+3n));
   return [add(center,mul(F(lo),fac)),add(center,mul(F(hi),fac))]
 }
 const rem=(i,n)=>i===1?1n:n%BigInt(i);
 function kernels(N,M){
   const a=Array.from({length:N+2},()=>[]);
   for(let i=1;i<=N+1;i++)for(let j=i;j<=N+1;j++){const p=lcm(BigInt(i),BigInt(j));a[i][j]=a[j][i]=phase(p,BigInt(M),n=>rem(i,n)*rem(j,n))}
   return a
 }
 function dotTail(a,b,K){
   let z=[zero,zero];for(let i=1;i<a.length;i++)if(a[i][0])for(let j=1;j<b.length;j++)if(b[j][0])z=plus(z,scale(K[i][j],mul(a[i],b[j])));
   return z
 }
 function vectors(t){
   const N=t.length+1,empty=()=>Array.from({length:N+2},()=>zero);
   const r=empty();r[1]=F(1n);r[2]=F(-1n);
   const h=t.map((_,i)=>{const k=i+2,v=empty();v[k]=F(1n,BigInt(k));v[k+1]=F(-1n,BigInt(k));return v});
   for(let j=0;j<t.length;j++)for(let i=1;i<r.length;i++)r[i]=sub(r[i],mul(t[j],h[j][i]));
   return {r,h}
 }
 function mu(n){let s=1n;for(let p=2n;p*p<=n;p++)if(n%p===0n){n/=p;s=-s;if(n%p===0n)return 0n}return n>1n?-s:s}
 function b(k,d){let z=zero;for(let m=1n;m*d<=k;m++)z=add(z,F(mu(m),m));return mul(F(k,d),z)}
 function inv(k,j){return sub(b(k,j+1n),b(k,j))}
 function penalty(G){
   const N=G.length+1;let J=zero;
   for(let j=2n;j<=BigInt(N);j++){let z=[zero,zero];for(let k=j;k<=BigInt(N);k++)z=plus(z,scale(G[Number(k)-2],inv(k,j)));J=add(J,mul(F(j*(j+1n)),sq(max(mag(z[0]),mag(z[1])))))}
   return J
 }
 function certify(t,M,bits=72,K=kernels(t.length+1,M)){
   const N=t.length+1;check(M>=N&&N>=2,"M>=N>=2");const {r,h}=vectors(t);
   let D=1n;for(const x of r)D=lcm(D,x[1]);const a=r.map(x=>x[0]*(D/x[1]));const P=acc(bits),G=t.map(()=>acc(bits));
   for(let n=1n;n<=BigInt(M);n++){let z=0n;for(let i=1;i<a.length;i++)z+=a[i]*rem(i,n);const w=n*(n+1n);P.push(z*z,D*D*w);
     for(let i=0;i<t.length;i++){const k=BigInt(i+2);G[i].push(z*(n%k-n%(k+1n)),D*k*w)}}
   const p=P.get(),g=G.map(x=>x.get()),T=dotTail(r,r,K);T[0]=max(zero,T[0]);check(cmp(T[0],T[1])<=0,"energy tail");
   const E=plus(p,T),full=g.map((x,i)=>plus(x,dotTail(r,h[i],K)));
   const J=penalty(full),Jp=penalty(g),lp=max(zero,sub(p[0],Jp)),lf=max(zero,sub(E[0],J));
   return {lower:max(lp,lf),upper:E[1],energy:E,full,partial:g,J,Jp,lp,lf}
 }
 // Untrusted search: floating midpoint of full tail kernel plus floating prefix Gram.
 // Certification does not depend on solver correctness.
 function suggest(N,M,K,bits=40){
   const {r,h}=vectors(Array.from({length:N-1},()=>zero)),d=N-1;
   const midpoint=x=>x.reduce((s,v)=>s+Number(v[0])/Number(v[1]),0)/2;
   const A=Array.from({length:d},()=>Array(d+1).fill(0));
   for(let n=2;n<=M;n++){const w=1/(n*(n+1)),v=1-n%2,H=Array.from({length:d},(_,i)=>(n%(i+2)-n%(i+3))/(i+2));
     for(let i=0;i<d;i++){A[i][d]+=w*v*H[i];for(let j=0;j<=i;j++)A[i][j]+=w*H[i]*H[j]}}
   for(let i=0;i<d;i++){A[i][d]+=midpoint(dotTail(r,h[i],K));for(let j=0;j<=i;j++)A[i][j]+=midpoint(dotTail(h[i],h[j],K))}
   for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)A[i][j]=A[j][i];
   for(let i=0;i<d;i++){let p=i;for(let j=i+1;j<d;j++)if(Math.abs(A[j][i])>Math.abs(A[p][i]))p=j;[A[i],A[p]]=[A[p],A[i]];const v=A[i][i];check(Number.isFinite(v)&&v!==0,"heuristic pivot");for(let j=i;j<=d;j++)A[i][j]/=v;for(let k=0;k<d;k++)if(k!==i){const u=A[k][i];for(let j=i;j<=d;j++)A[k][j]-=u*A[i][j]}}
   const S=1n<<BigInt(bits);return A.map(x=>F(BigInt(Math.round(x[d]*Number(S))),S))
 }
 function selfTest(){
   let phaseChecks=0,cutoffChecks=0,perturbChecks=0;
   // Independently shift the cutoff: tail(M)=prefix(M+1..L)+tail(L).
   for(let p=1;p<=12;p++)for(let M=1;M<=4;M++){const P=BigInt(p),m=BigInt(M),L=m+17n,fn=n=>(n%P)**2n-3n*(n%P)-2n;
     const a=phase(P,m,fn),b=phase(P,L,fn);let s=zero;for(let n=m+1n;n<=L;n++)s=add(s,F(fn(n),n*(n+1n)));const z=plus(b,[s,s]);check(cmp(a[0],z[1])<=0&&cmp(z[0],a[1])<=0,"phase shift");phaseChecks++}
   for(const N of [2,4,8]){
     const M=128,K=kernels(N,M),t=suggest(N,M,K),a=certify(t,M,48,K),b=certify(t,256,72);
     check(cmp(a.lower,b.upper)<=0&&cmp(b.lower,a.upper)<=0,"distance cutoff overlap");
     for(let i=0;i<t.length;i++){const x=t.map((q,j)=>i===j?add(q,F(1n,7n)):q),z=certify(x,M,72,K);check(cmp(a.lower,z.energy[1])<=0&&cmp(z.lower,a.energy[1])<=0,"perturbation bounds");perturbChecks++}
     cutoffChecks++;
   }
   const bad=certify([F(-1n)],2,72);check(bad.partial[0].every(x=>cmp(x,zero)===0),"prefix stationary");
   // M=2 phase enclosure can be loose; certify the same candidate at M=256.
   const bad2=certify([F(-1n)],256,72);check(cmp(bad2.full[0][0],zero)>0||cmp(bad2.full[0][1],zero)<0,"full nonstationary");
   const rows=[];
   for(const [N,M] of [[4,512],[8,1024],[16,2048],[32,4096],[64,8192]]){
     const K=kernels(N,M),t=suggest(N,M,K),a=certify(t,M,72,K);check(cmp(a.lower,a.upper)<=0,"certificate order");
     rows.push({N,M,lower:decimal(a.lower),upper:decimal(a.upper,true),prefixLower:decimal(a.lp),fullLower:decimal(a.lf),gap:decimal(sub(a.upper,a.lower),true),penalty:decimal(a.J,true),coefficients:t.map(x=>x.map(String))})
   }
   return {phaseChecks,cutoffChecks,perturbChecks,badFull:bad2.full[0].map((x,i)=>decimal(x,!!i)),rows}
 }
 return {F,phase,kernels,suggest,certify,selfTest}
}
if(typeof module!=='undefined'){const R=research040();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
