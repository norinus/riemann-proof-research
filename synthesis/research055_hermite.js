// Exact finite Hermite-Sylvester gate; no assertion of RH.
function research055(){
 const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
 function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>Q(-a[0],a[1]),sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],str=a=>a.join("/");
 const sum=xs=>xs.reduce(add,Q(0)),pow=(a,n)=>Array.from({length:n},()=>a).reduce(mul,Q(1));
 function hermite(c){const d=c.length-1;if(d<1||!c[d][0])throw Error("nonconstant polynomial with nonzero leading coefficient required");const a=Array.from({length:d+1},(_,i)=>div(c[d-i],c[d]));const s=[Q(d)];for(let k=1;k<=2*d-2;k++){let v=Q(0);for(let i=1;i<=Math.min(k-1,d);i++)v=add(v,mul(a[i],s[k-i]));if(k<=d)v=add(v,mul(Q(k),a[k]));s.push(neg(v))}return Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>s[i+j]))}
 function psd(A){let m=A.map(r=>r.slice());while(m.length){const n=m.length;for(let i=0;i<n;i++){if(m[i][i][0]<0n)return false;if(!m[i][i][0]&&m[i].some(x=>x[0]!==0n))return false}const p=m.findIndex((r,i)=>r[i][0]>0n);if(p<0)return true;const ids=Array.from({length:n},(_,i)=>i).filter(i=>i!==p);m=ids.map(i=>ids.map(j=>sub(m[i][j],div(mul(m[i][p],m[p][j]),m[p][p]))))}return true}
 function det(A){const m=A.map(r=>r.slice());let d=Q(1);for(let i=0;i<m.length;i++){const p=m.findIndex((r,j)=>j>=i&&r[i][0]!==0n);if(p<0)return Q(0);if(p!==i){[m[p],m[i]]=[m[i],m[p]];d=neg(d)}const t=m[i][i];d=mul(d,t);for(let j=i+1;j<m.length;j++){const v=div(m[j][i],t);for(let k=i+1;k<m.length;k++)m[j][k]=sub(m[j][k],mul(v,m[i][k]));m[j][i]=Q(0)}}return d}
 function allMinors(A){const n=A.length;for(let mask=1;mask<2**n;mask++){const ids=Array.from({length:n},(_,i)=>i).filter(i=>Math.floor(mask/2**i)%2);if(det(ids.map(i=>ids.map(j=>A[i][j])))[0]<0n)return false}return true}
 function conv(a,b){const c=Array.from({length:a.length+b.length-1},()=>Q(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c}
 const fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n),choose=(n,k)=>fact(n)/(fact(k)*fact(n-k));
 const gamma=(n,c,t)=>add(mul(c,pow(div(t,Q(2)),n)),sum(Array.from({length:n+1},(_,k)=>mul(Q(choose(n,k)*fact(k),fact(2*k)),pow(div(t,Q(2)),n-k)))));
 const jensen=(g,d,n)=>Array.from({length:d+1},(_,k)=>mul(Q(choose(d,k)),g[n+k]));
 const disc=c=>mul(det(hermite(c)),pow(c[c.length-1],2*c.length-4));
 const counts={real:0,nonreal:0,rootMoments:0,principalMinor:0,witness:0,boundary:0};
 function check(v,k){if(!v)throw Error("test failed "+k);counts[k]++}
 for(let i=0;i<120;i++){const d=2+i%7;const roots=Array.from({length:d},(_,j)=>Q((i*7+j*j*3)%13-6,(j%3)+1));let p=[Q(1)];for(const r of roots)p=conv(p,[neg(r),Q(1)]);const H=hermite(p);check(psd(H),"real");for(let j=0;j<d;j++)for(let k=0;k<d;k++)check(eq(H[j][k],sum(roots.map(r=>pow(r,j+k)))),"rootMoments");let bad=[Q(2+(i%5)),Q(0),Q(1)];for(const r of roots.slice(2))bad=conv(bad,[neg(r),Q(1)]);const B=hermite(bad);check(!psd(B),"nonreal");if(i<28){check(allMinors(H)===psd(H),"principalMinor");check(allMinors(B)===psd(B),"principalMinor")}}
 const g=Array.from({length:5},(_,n)=>gamma(n,Q(61,40),Q(2)));
 const expected=[Q(101,40),Q(121,40),Q(433,120),Q(257,60),Q(2833,560)];
 for(let i=0;i<5;i++)check(eq(g[i],expected[i]),"witness");
 const witnesses=[[2,0,Q(19,120)],[2,1,Q(907,3600)],[2,2,Q(18677,50400)],[3,0,Q(997,2560000)],[3,1,Q(1415941,501760000)],[4,0,Q(-54707,47416320000)]];
 for(const [d,n,v] of witnesses){const p=jensen(g,d,n);check(eq(disc(p),v),"witness");check(psd(hermite(p))===(d<4),"witness")}
 check(!psd([[Q(1),Q(0),Q(0)],[Q(0),Q(0),Q(0)],[Q(0),Q(0),Q(-1)]]),"boundary");
 check(!psd([[Q(0),Q(1)],[Q(1),Q(0)]]),"boundary");
 check(psd([[Q(0),Q(0)],[Q(0),Q(1)]]),"boundary");
 check(psd(hermite([Q(-1),Q(3),Q(-3),Q(1)])),"boundary");
 const report={counts,total:Object.values(counts).reduce((a,b)=>a+b,0),gamma:g.map(str),quarticHermiteDet:str(det(hermite(jensen(g,4,0))))};
 return report;
}
console.log(JSON.stringify(research055(), null, 2));
