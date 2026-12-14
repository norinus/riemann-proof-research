// Research 042 extension: exact minimization of full unweighted periodic mean square.
function research042Mean(R){
 const F=R.F,zero=F(0),one=F(1),add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>mul(a,a),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],check=(x,m)=>{if(!x)throw Error(m)};
 function mu(n){let s=1n;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0n}return n>1?-s:s}
 function solve(L){check(Number.isSafeInteger(L)&&L>=2,"L>=2");const J=Array.from({length:L+1},(_,i)=>BigInt(i)**2n),phi=Array.from({length:L+1},(_,i)=>BigInt(i));for(let d=1;d<=L;d++)for(let k=2*d;k<=L;k+=d){J[k]-=J[d];phi[k]-=phi[d]}
  let S=zero,B=zero,C=zero;
  for(let d=2;d<=L;d++){S=add(S,F(mu(d)**2n,J[d]));B=add(B,F(mu(d)*phi[d],J[d]));C=add(C,F(phi[d]**2n,J[d]))}
  const D=sub(C,div(sq(B),S)),m0=add(one,div(B,mul(F(2),S))),t=div(mul(F(6),m0),add(one,mul(F(3),D)));
  check(D[0]>=0n,"nonnegative orthogonal norm");
  const z=Array(L+1).fill(zero);z[1]=one;
  for(let d=2;d<=L;d++)z[d]=add(div(F(-mu(d),J[d]),S),mul(t,sub(F(phi[d],J[d]),mul(div(B,S),F(mu(d),J[d])))));
  const c=R.inverse(z),minimum=add(div(one,mul(F(12),S)),div(sq(m0),add(one,mul(F(3),D))));
  check(eq(R.multiples(c)[1],one),"affine constraint");
  check(eq(R.moments(c).energy,minimum),"mean square minimum formula");
  return {c,z,minimum,D,varianceMinimum:div(one,mul(F(12),S)),distance:sq(t)[0]===0n?zero:mul(sq(t),D)};
 }
 function selfTest(){
  let perturbChecks=0,exactChecks=0;const rows=[];
  for(const L of [2,3,4,5,8,16,32,64,128,256,512]){
   const o=solve(L);exactChecks++;
   for(let k=3;k<=Math.min(L,8);k++){
    // Change c_k by 1/7 and c_2 by -2/(7k), keeping r(1)=0.
    const c=o.c.slice();c[k]=add(c[k],F(1,7));c[2]=sub(c[2],F(2,7*k));
    const diff=c.map((v,i)=>sub(v,o.c[i])),a=R.moments(c),b=R.moments(o.c);
    const dm=sub(a.mean,b.mean),dz=R.multiples(diff);
    let q=zero;const J=Array.from({length:L+1},(_,i)=>BigInt(i)**2n);for(let d=1;d<=L;d++)for(let j=2*d;j<=L;j+=d)J[j]-=J[d];
    for(let d=2;d<=L;d++)q=add(q,mul(F(J[d],12n),sq(dz[d])));
    check(eq(sub(a.energy,o.minimum),add(sq(dm),q)),"exact Pythagorean optimality");perturbChecks++;
   }
   const show=a=>Number(a[0]*10n**14n/a[1])/1e14;
   rows.push({L,meanSquare:show(o.minimum),c2:show(o.c[2]),pointLower:show(div(sq(sub(o.c[2],one)),F(6))),weightedDistance:show(o.distance)});
  }
  return {exactChecks,perturbChecks,rows};
 }
 return {solve,selfTest};
}
if(typeof module!=='undefined'){const R=research042Mean(require('./research042.js'));module.exports=R;if(require.main===module)console.log(JSON.stringify(R.selfTest(),null,2));}
