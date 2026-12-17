// Research 045: exact rational finite regression and infinite-energy interval certificates.
function research045(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 function F(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}let g=gcd(a,b);return [a/g,b/g]}
 const z=F(0),o=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0},sum=a=>a.reduce(add,z);
 const check=(x,m)=>{if(!x)throw Error(m)},eq=(a,b,m)=>check(cmp(a,b)===0,m);
 function mu(n){let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0}return n>1?-s:s}
 function norm(q){return sum(q.slice(1).map((a,i)=>mul(a,F(1,i+1))))}
 function A(q,n){let s=z;for(let k=1;k<q.length&&k<=n;k++)if(q[k][0])s=add(s,mul(q[k],F(Math.floor(n/k))));return s}
 const r=(q,n)=>sub(o,A(q,n));
 function b(q,n){let s=z;for(let k=1;k<q.length&&k<=n;k++)if(n%k===0)s=add(s,q[k]);return n===1?sub(s,o):s}
 function initial(K){const q=Array(K+2).fill(z);for(let k=1;k<=K;k++)q[k]=F(mu(k));q[K+1]=mul(F(-(K+1)),norm(q));return q}
 function update(q,M,t=o){eq(q[1],o,"q1");eq(norm(q),z,"normalization");
 check(Number.isSafeInteger(M)&&M>=2,"M");const out=Array((q.length-1)*M+1).fill(z);for(let k=1;k<q.length;k++)out[k]=q[k];
 for(let m=2;m<=M;m++){const v=neg(mul(t,b(q,m)));if(v[0])for(let k=1;k<q.length;k++)if(q[k][0])out[m*k]=add(out[m*k],mul(v,q[k]))}return out}
 function energy(q,N=4096,bits=64){eq(norm(q),z,"normalization");
 let den=1n;for(const a of q)den=den/gcd(den,a[1])*a[1];
 const p=q.map(a=>a[0]*(den/a[1])),active=p.map((v,k)=>[k,v]).filter(([k,v])=>k&&v);
 let lo=0n,hi=0n;const S=1n<<BigInt(bits);let R=den;for(const [k,v] of active)if(k>=2)R+=abs(v);
 for(let n=1;n<=N;n++){let num=den;for(const [k,v] of active)num-=v*BigInt(Math.floor(n/k));
 const u=num*num*S,d=den*den*BigInt(n)*BigInt(n+1);lo+=u/d;hi+=(u+d-1n)/d}
 const u=R*R*S,d=den*den*BigInt(N+1);hi+=(u+d-1n)/d;return {lo,hi,S}}
 function selfTest(){let prefix=0,identity=0,convolution=0,norms=0,blocks=0;
 for(let K=1;K<=10;K++){const q=initial(K),M=(K+1)**2-1,Q=update(q,M);eq(norm(Q),z,"preserved normalization");norms++;
 for(let n=1;n<=M;n++){eq(r(Q,n),z,"squared prefix");prefix++}
 for(const t of [F(-1,2),z,F(1,2),o]){const Q=update(q,Math.min(M,12),t),cut=Math.min(M,12);eq(norm(Q),z,"damped normalization");norms++;
 for(let n=1;n<=40;n++){let v=z;for(let m=2;m<=Math.min(n,cut);m++)v=add(v,mul(b(q,m),A(q,Math.floor(n/m))));eq(r(Q,n),add(r(q,n),mul(t,v)),"dilation identity");identity++;
 let B=b(q,n);if(n<=cut)B=sub(B,mul(t,b(q,n)));for(let m=2;m<=Math.min(cut,n);m++)if(n%m===0)B=sub(B,mul(t,mul(b(q,m),b(q,n/m))));eq(b(Q,n),B,"Dirichlet identity");convolution++}
 }}
 for(let m=2;m<=8;m++)for(let k=1;k<=16;k++){let s=z;for(let n=m*k;n<m*(k+1);n++)s=add(s,F(1,n*(n+1)));eq(s,F(1,m*k*(k+1)),"block mass");blocks++}
 const rows=[];for(const [K,M,t] of [[1,2,o],[1,3,o],[1,3,F(1,2)],[2,8,o],[3,15,o]]){let q=initial(K),Q=update(q,M,t),e=energy(q),f=energy(Q);let verdict=f.hi<e.lo?"decrease":f.lo>e.hi?"increase":"unresolved";let expected=K===1&&(M===2||cmp(t,o)!==0)?"decrease":"increase";check(verdict===expected,"full energy comparison "+K+" "+M);rows.push({K,M,t:t.join("/"),base:[String(e.lo),String(e.hi)],next:[String(f.lo),String(f.hi)],scale:String(e.S),verdict,baseDecimal:[Number(e.lo)/Number(e.S),Number(e.hi)/Number(e.S)],nextDecimal:[Number(f.lo)/Number(f.S),Number(f.hi)/Number(f.S)]})}
 let rejected=0;try{update([z,o],2)}catch(e){if(e.message!=="normalization")throw e;rejected++}check(rejected===1,"reject");
 return {prefix,identity,convolution,norms,blocks,rejected,rows};
 }
 return {selfTest,initial,update,energy};
}
if(typeof module!=='undefined'){const R=research045();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
