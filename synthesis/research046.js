// Research 046: exact rational regression for fixed-factor obstruction.
function research046(){
 const abs=a=>a<0n?-a:a;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
 const z=F(0),o=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{let v=a[0]*b[1]-b[0]*a[1];return v<0n?-1:v>0n?1:0},sum=a=>a.reduce(add,z),str=a=>a.join("/"),at=(a,i)=>a[i]??z;
 const ck=(x,m)=>{if(!x)throw Error(m)},eq=(a,b,m)=>ck(cmp(a,b)===0,m);
 function norm(q){return sum(q.slice(1).map((v,i)=>div(v,F(i+1))))}
 function conv(a,b){const q=Array((a.length-1)*(b.length-1)+1).fill(z);for(let i=1;i<a.length;i++)for(let j=1;j<b.length;j++)q[i*j]=add(q[i*j],mul(a[i],b[j]));return q}
 function A(q,x){return sum(q.slice(1).map((v,i)=>mul(v,F(x[0]/(x[1]*BigInt(i+1))))))}
 const r=(q,x)=>sub(o,A(q,x));
 function factor(q){for(let a=1;a<q.length;a+=2){let s=z;for(let i=a,j=0;i<q.length;i*=2,j++)s=add(s,div(q[i],F(2n**BigInt(j))));if(s[0])return false}return true}
 function energy(q,N=8192,bits=72){eq(norm(q),z,"normalization");eq(q[1],o,"q1");let den=1n;for(let v of q)den=den/gcd(den,v[1])*v[1];const p=q.map(v=>v[0]*(den/v[1])),active=p.map((v,k)=>[k,v]).filter(([k,v])=>k&&v);let R=den;for(let [k,v] of active)if(k>=2)R+=abs(v);let S=1n<<BigInt(bits),lo=0n,hi=0n;for(let n=1;n<=N;n++){let a=den;for(let [k,v] of active)a-=v*BigInt(Math.floor(n/k));let u=a*a*S,d=den*den*BigInt(n)*BigInt(n+1);lo+=u/d;hi+=(u+d-1n)/d}let u=R*R*S,d=den*den*BigInt(N+1);hi+=(u+d-1n)/d;return {lo:F(lo,S),hi:F(hi,S)}}
 function logBounds(){let l=z;for(let j=0;j<5;j++){let k=2*j+1;l=add(l,F(2n,BigInt(k)*3n**BigInt(k)))}let u=add(l,F(18n,88n*3n**11n));return [l,u]}
 const q0=[z,o,F(-2)];
 function update(q,M){const h=Array(M+1).fill(z);h[1]=o;for(let m=2;m<=M;m++){let b=z;for(let k=1;k<q.length&&k<=m;k++)if(m%k===0)b=add(b,q[k]);h[m]=neg(b)}return conv(q,h)}
 function selfTest(){
 let telescopes=0,cauchy=0,factorChecks=0,block=0,prefix=0;
 const [l,u]=logBounds(),bound=sub(F(2),mul(F(4),mul(u,u)));ck(cmp(u,F(1))<0,"log upper <1");ck(cmp(bound,F(39,500))>0,"rational barrier");
 for(let i=0;i<24;i++){const h=[z,o,F(i-12,3),F((i*7)%11-5,4),F((i*3)%7-3,5)];const q=conv(q0,h);eq(norm(q),z,"normalization");ck(factor(q),"factor");factorChecks++;
 for(let a=8;a<16;a++){const x=F(a,8);for(let J=1;J<=6;J++){let sm=z,sq=z;for(let j=0;j<=J;j++){let k=F(2n**BigInt(j)),v=r(q,mul(x,k));sm=add(sm,div(v,k));sq=add(sq,div(mul(v,v),k))}
 let k=F(2n**BigInt(J));eq(sm,sub(sub(F(2),div(o,k)),div(A(h,mul(x,k)),k)),"telescoping");telescopes++;ck(cmp(mul(sm,sm),mul(sub(o,div(o,k)),sq))<=0,"finite cauchy");cauchy++;
 }}
 }
 for(let j=0;j<=7;j++){let a=2**j,b=2*a-1;let v=z;for(let n=a;n<=b;n++)v=add(v,F(1,n*(n+1)));eq(v,F(1,2*a),"dyadic mass");block++}
 let q=q0;const rows=[];for(let K of [1,3,15]){ck(factor(q),"Newton factor");factorChecks++;for(let n=1;n<=K;n++){eq(r(q,F(n)),z,"prefix");prefix++}let e=energy(q);ck(cmp(e.hi,bound)>=0,"barrier consistency");rows.push({K,lo:str(e.lo),hi:str(e.hi),loDecimal:Number(e.lo[0])/Number(e.lo[1]),hiDecimal:Number(e.hi[0])/Number(e.hi[1])});if(K<15)q=update(q,(K+1)**2-1)}
 const escape=[z,o,F(-1),F(-1),F(-2,3)];ck(!factor(escape),"escape nonfactor");factorChecks++;for(let n=1;n<=3;n++){eq(r(escape,F(n)),z,"escape prefix");prefix++}const e=energy(escape);ck(cmp(e.hi,bound)<0,"escape certified below barrier");
 return {telescopes,cauchy,factorChecks,block,prefix,logUpper:str(u),barrier:str(bound),barrierDecimal:Number(bound[0])/Number(bound[1]),rows,escape:{lo:str(e.lo),hi:str(e.hi),loDecimal:Number(e.lo[0])/Number(e.lo[1]),hiDecimal:Number(e.hi[0])/Number(e.hi[1])}};
 }
 return {selfTest,factor,energy,conv};
}
if(typeof module!=='undefined'){const R=research046();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
