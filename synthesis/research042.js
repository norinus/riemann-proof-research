// Research 042: Jordan-totient diagonalization of periodic variance, exact rational checks.
function research042(){
 const abs=x=>x<0n?-x:x;
 function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
 const lcm=(a,b)=>a/gcd(a,b)*b;
 function F(a,b=1n){a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero denominator");if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
 const zero=F(0),one=F(1);
 const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),mag=a=>F(abs(a[0]),a[1]),cmp=(a,b)=>{const x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};
 const sum=a=>a.reduce(add,zero),check=(v,msg)=>{if(!v)throw Error(msg)},eq=(a,b,msg)=>check(cmp(a,b)===0,msg);
 function mu(n){let s=1n;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0n}return n>1?-s:s}
 function jordan(L){const J=Array.from({length:L+1},(_,i)=>BigInt(i)**2n);for(let d=1;d<=L;d++)for(let k=2*d;k<=L;k+=d)J[k]-=J[d];return J}
 function f(k,n){return F(n%k,k)}
 // c[0],c[1] unused; residual r=1-sum_{k>=2} c[k] f_k.
 function residual(c,n){let r=one;for(let k=2;k<c.length;k++)r=sub(r,mul(c[k],f(k,n)));return r}
 function multiples(c){const L=c.length-1,z=Array(L+1).fill(zero);for(let d=1;d<=L;d++)for(let k=Math.max(2,d);k<=L;k+=d)z[d]=add(z[d],div(c[k],F(k)));return z}
 function inverse(z){const L=z.length-1,c=Array(L+1).fill(zero);for(let k=2;k<=L;k++)for(let m=1;k*m<=L;m++)c[k]=add(c[k],mul(F(BigInt(k)*mu(m)),z[k*m]));return c}
 function moments(c){const L=c.length-1,J=jordan(L),z=multiples(c);
  const mean=sub(one,sum(c.slice(2).map((v,i)=>mul(v,F(i+1,2*(i+2))))));
  let variance=zero;for(let d=2;d<=L;d++)variance=add(variance,mul(F(J[d],12n),sq(z[d])));
  return {mean,variance,energy:add(sq(mean),variance),z}
 }
 function varianceMinimizer(L){check(Number.isSafeInteger(L)&&L>=2,"L>=2");const J=jordan(L);let S=zero;for(let d=2;d<=L;d++)S=add(S,F(mu(d)**2n,J[d]));
  const z=Array(L+1).fill(zero);z[1]=one;for(let d=2;d<=L;d++)z[d]=div(F(-mu(d),J[d]),S);
  const c=inverse(z);eq(multiples(c)[1],one,"affine constraint");return {c,S,z,variance:div(one,mul(F(12),S))}
 }
 // First Abel sum with analytic mean and an O(L^2) pairwise period envelope.
 // For 0<=q<=1 and period p, every centered partial sum has |S|<=p/4.
 function tail(c,M){check(Number.isSafeInteger(M)&&M>=0,"M>=0");
  const L=c.length-1,a=[zero,one,...c.slice(2).map(neg)],A=moments(c).energy;
  let budget=zero;
  for(let i=1;i<=L;i++)for(let j=1;j<=L;j++)if(i!==1||j!==1)budget=add(budget,mul(mag(mul(a[i],a[j])),F(lcm(BigInt(i),BigInt(j)),4n)));
  const center=div(A,F(M+1)),radius=div(budget,F(BigInt(M+1)*BigInt(M+2))),lo=sub(center,radius);
  return {lo:cmp(lo,zero)>0?lo:zero,hi:add(center,radius),center,radius,budget}
 }
 function periodDirect(c){let p=1n;for(let k=2;k<c.length;k++)p=lcm(p,BigInt(k));check(p<=50000n,"test period budget");let mean=zero,energy=zero;
  for(let n=1;n<=Number(p);n++){const r=residual(c,n);mean=add(mean,r);energy=add(energy,sq(r))}
  mean=div(mean,F(p));energy=div(energy,F(p));return {mean,energy,variance:sub(energy,sq(mean))}
 }
 function selfTest(){
  let crtChecks=0,momentChecks=0,inverseChecks=0,optimalityChecks=0,tailChecks=0,centeredChecks=0;
  for(let i=2;i<=12;i++)for(let j=2;j<=12;j++){
   const p=Number(lcm(BigInt(i),BigInt(j)));let s=zero;
   for(let n=1;n<=p;n++)s=add(s,mul(sub(f(i,n),F(i-1,2*i)),sub(f(j,n),F(j-1,2*j))));
   eq(div(s,F(p)),F(gcd(BigInt(i),BigInt(j))**2n-1n,12n*BigInt(i*j)),"CRT covariance");crtChecks++;
   for(let phase=0;phase<3;phase++){let total=zero;const q=Array.from({length:p},(_,k)=>mul(f(i,phase+k+1),f(j,phase+k+1)));total=sum(q);let pref=zero;for(let k=1;k<=p;k++){pref=add(pref,q[k-1]);check(cmp(mag(sub(pref,mul(F(k,p),total))),F(p,4))<=0,"centered partial sum");centeredChecks++}}
  }
  for(let L=2;L<=9;L++){
   const opt=varianceMinimizer(L),mo=moments(opt.c),direct=periodDirect(opt.c);
   eq(mo.mean,direct.mean,"mean");eq(mo.energy,direct.energy,"energy");eq(mo.variance,opt.variance,"variance optimum");momentChecks++;
   for(let k=2;k<=L;k++){eq(multiples(opt.c)[k],opt.z[k],"multiple inverse");inverseChecks++}
   for(let seed=1;seed<=3;seed++){
    const c=Array(L+1).fill(zero);for(let k=3;k<=L;k++)c[k]=F((k*seed)%7-3,k+seed);
    c[2]=mul(F(2),sub(one,sum(c.slice(3).map((a,i)=>div(a,F(i+3))))));
    const a=moments(c);eq(a.variance,periodDirect(c).variance,"arbitrary coefficients variance");momentChecks++;
    check(cmp(a.variance,opt.variance)>=0,"variance lower");optimalityChecks++;
    for(const M of [L,20+L]){const t=tail(c,M),u=tail(c,M+31);let s=zero;for(let n=M+1;n<=M+31;n++)s=add(s,div(sq(residual(c,n)),F(n*(n+1))));check(cmp(t.lo,add(s,u.hi))<=0&&cmp(add(s,u.lo),t.hi)<=0,"tail phase overlap");tailChecks++}
   }
  }
  const rows=[];
  for(const L of [4,8,16,32,64,128,256,512]){
   const o=varianceMinimizer(L),r2=residual(o.c,2);
   rows.push({L,variance:Number(o.variance[0])/Number(o.variance[1]),c2:Number(o.c[2][0])/Number(o.c[2][1]),pointLower:Number(sq(r2)[0])/Number(sq(r2)[1])/6});
   // Floating display uses separately rounded rational via fixed scale to avoid overflow.
   const show=a=>Number(a[0]*10n**14n/a[1])/1e14;
   rows[rows.length-1]={L,variance:show(o.variance),c2:show(o.c[2]),pointLower:show(div(sq(r2),F(6)))};
  }
  return {crtChecks,momentChecks,inverseChecks,optimalityChecks,tailChecks,centeredChecks,rows};
 }
 return {F,moments,multiples,inverse,varianceMinimizer,tail,selfTest};
}
if(typeof module!=='undefined'){const R=research042();module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
