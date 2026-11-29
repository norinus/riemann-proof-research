// Reproduce Research 027 follow-up using Node.js, no dependencies.
// Floating point proposes coefficients; the certificates, comparisons, and printed endpoints use BigInt rationals.

const abs=x=>x<0n?-x:x;const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;};
const rat=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero divisor");if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return [a/g,b/g];};
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(x,y)=>add(x,neg(y)),mul=([a,b],[c,d])=>rat(a*c,b*d),div=(x,[c,d])=>mul(x,rat(d,c)),cmp=([a,b],[c,d])=>a*d-c*b;
const mn=(x,y)=>cmp(x,y)<=0n?x:y,mx=(x,y)=>cmp(x,y)>=0n?x:y, num=([a,b])=>Number(a)/Number(b), rs=([a,b])=>a+"/"+b,zero=rat(0),one=rat(1),sq=x=>mul(x,x);
const w=n=>rat(1,BigInt(n)*BigInt(n+1));
function components(c){
 let N=c.length+1, out=[{p:1,f:()=>one}];
 let f=(n,i)=>rat(n%i,i);
 for(let i=2;i<=N;i++){
  const ci=c[i-2];if(!ci[0])continue;
  out.push({p:i,f:n=>{let a=mul(ci,f(n,i));return sub(sq(a),mul(rat(2),a));}});
  for(let j=i+1;j<=N;j++){const cj=c[j-2];if(!cj[0])continue;
   out.push({p:i*j/Number(gcd(BigInt(i),BigInt(j))),f:n=>mul(rat(2),mul(mul(ci,cj),mul(f(n,i),f(n,j))))});
  }
 }
 return out;
}
function table(h,p){
 const arr=Array.from({length:p},(_,n)=>h(n));const mean=div(arr.reduce(add,zero),rat(p));
 const u0=[zero];for(let i=1;i<p;i++)u0.push(add(u0[i-1],sub(arr[i],mean)));
 let uAvg=div(u0.reduce(add,zero),rat(p));let u=u0.map(x=>sub(x,uAvg));
 const v=[zero];for(let i=1;i<p;i++)v.push(add(v[i-1],u[i]));
 for(let i=0;i<p;i++){
  const j=(i+p-1)%p;
  if(cmp(sub(u[i],u[j]),sub(arr[i],mean))||cmp(sub(v[i],v[j]),u[i]))throw Error("phase");
 }
 const lo=u.reduce(mn),hi=u.reduce(mx),vLo=v.reduce(mn),vHi=v.reduce(mx);
 if(cmp(mul(rat(4),sub(vHi,vLo)),mul(rat(p),sub(hi,lo)))>0n)throw Error("range");
 return {p,mean,u,v,lo,hi,vLo,vHi};
}
function certificate(tables,M){
 let oldLo=zero,oldHi=zero,lo=zero,hi=zero;
 let W=w(M+1),D=sub(W,w(M+2));
 for(const t of tables){let u=t.u[M%t.p],v=t.v[M%t.p],A=div(t.mean,rat(M+1)), C=sub(A,mul(u,W));
  oldLo=add(oldLo,add(C,mul(t.lo,W)));oldHi=add(oldHi,add(C,mul(t.hi,W)));
  lo=add(lo,add(C,mul(sub(t.vLo,v),D)));hi=add(hi,add(C,mul(sub(t.vHi,v),D)));
 }
 return {rawOld:[oldLo,oldHi],rawNew:[lo,hi],old:[mx(zero,oldLo),oldHi],both:[mx(zero,mx(oldLo,lo)),mn(oldHi,hi)]};
}
function exactPrefix(c,M){let s=zero;for(let n=1;n<=M;n++){let r=one;for(let i=2;i<=c.length+1;i++)r=sub(r,mul(c[i-2],rat(n%i,i)));s=add(s,mul(sq(r),w(n)));}return s;}
function fit(N,M){
 let mat=Array.from({length:N-1},()=>Array(N).fill(0));
 for(let n=1;n<=M;n++){let a=Array.from({length:N-1},(_,i)=>(n%(i+2))/(i+2)),v=1/(n*(n+1));
 for(let i=0;i<N-1;i++){for(let j=0;j<N-1;j++)mat[i][j]+=a[i]*a[j]*v;mat[i][N-1]+=a[i]*v;}}
 for(let i=0;i<N-1;i++){let p=mat[i][i];for(let j=i;j<N;j++)mat[i][j]/=p;for(let k=0;k<N-1;k++)if(k!==i){let x=mat[k][i];for(let j=i;j<N;j++)mat[k][j]-=x*mat[i][j];}}
 return mat.map(row=>rat(Math.round(row[N-1]*1e6),1e6));
}
function mu(n){let sign=1;for(let i=2;i*i<=n;i++)if(n%i===0){n/=i;sign=-sign;if(n%i===0)return 0;}return n>1?-sign:sign;}
function periodOpt(N){
 const phi=d=>Array.from({length:d},(_,k)=>Number(gcd(BigInt(d),BigInt(k+1))===1n)).reduce((a,b)=>a+b,0);
 const J=d=>{let out=BigInt(d)*BigInt(d);for(let k=2;k<=d;k++)if(d%k===0&&phi(k)===k-1)out=out/BigInt(k*k)*BigInt(k*k-1);return out;};
 let den=one;for(let d=2;d<=N;d++)den=add(den,rat(3*phi(d)**2,J(d)));
 let ds=Array.from({length:N+1},(_,d)=>d<2?zero:div(rat(6*phi(d),J(d)),den));
 return Array.from({length:N-1},(_,ix)=>{let i=ix+2,s=zero;for(let j=i;j<=N;j+=i)s=add(s,mul(rat(mu(j/i)),ds[j]));return mul(rat(i),s);});
}
function analyze(name,c,M){
 const tabs=components(c).map(({p,f})=>table(f,p)), a=certificate(tabs,M), pre=exactPrefix(c,M);
 let K=M*3, p2=exactPrefix(c,K), b=certificate(tabs,K), cb=b.both.map(x=>add(x,sub(p2,pre)));
 if(cmp(a.both[0],a.both[1])>0n||cmp(a.both[0],cb[1])>0n||cmp(cb[0],a.both[1])>0n)throw Error("intersection");
 // A direct finite sum plus globally valid |r| <= 1 + sum|c| upper tail (not used in tight endpoints).
 const maxResidual=c.reduce((s,[a,b])=>add(s,[abs(a),b]),one);
 let crudeHi=add(sub(p2,pre),div(sq(maxResidual),rat(K+1)));
 if(cmp(a.both[1],sub(p2,pre))<0n||cmp(a.both[0],crudeHi)>0n)throw Error("crude");
 return {name,N:c.length+1,M,c:c.map(rs),periodAverage:num(tabs.map(t=>t.mean).reduce(add,zero)),oldWidth:num(sub(a.old[1],a.old[0])),width:num(sub(a.both[1],a.both[0])),total:a.both.map(x=>num(add(x,pre))),bounds:a.both,pre,external:cb};
}

const denominator=1000000;
const frozen={
 4:[865162,1061668,709733],
 8:[899018,903089,170540,678591,-420686,585072,76670],
 12:[923866,895171,142383,744880,-502690,555885,24593,112909,-443222,485255,7499],
};
function strictlyBelow(a,b){return cmp(add(a.pre,a.bounds[1]),add(b.pre,b.bounds[0]))<0n;}
function outward(x,lo){
 const scale=1000000000000n, a=x[0]*scale,b=x[1];
 if(a<0n)throw Error("negative error");
 const q=lo?a/b:(a+b-1n)/b;
 return (q/scale)+"."+(q%scale).toString().padStart(12,"0");
}
function display(x){return {...x,c:undefined,pre:undefined,bounds:undefined,external:undefined,total:x.bounds.map((v,i)=>outward(add(v,x.pre),!i))};}
let logLo=zero;
for(let k=0;k<12;k++)logLo=add(logLo,rat(2,BigInt(2*k+1)*3n**BigInt(2*k+1)));
let logHi=add(logLo,rat(2*9,BigInt(8*25)*3n**25n));
const output=[];
for(const M of [8,32,128]){
 let a=analyze("alternating",[rat(2)],M);
 if(cmp(add(a.pre,a.bounds[0]),sub(one,logHi))>0n||cmp(sub(one,logLo),add(a.pre,a.bounds[1]))>0n)throw Error("1-ln(2) oracle");
 let width=sub(a.bounds[1],a.bounds[0]);
 if(cmp(width,rat(1,2n*BigInt(M+1)*BigInt(M+2)*BigInt(M+3))))throw Error("width");
 output.push(display(a));
}
for(const N of [4,8,12]){
 const M=128;
 const f=frozen[N].map(x=>rat(x,denominator));
 if(f.some((x,i)=>cmp(x,fit(N,M)[i])))throw Error("fit candidate drift");
 const a=analyze("weighted rounded",f,M), b=analyze("period minimum",periodOpt(N),M), c=analyze("Mobius",Array.from({length:N-1},(_,j)=>rat(-mu(j+2))),M);
 if(!strictlyBelow(a,b)||!strictlyBelow(a,c))throw Error("exact ranking");
 for(const item of [a,b,c])output.push(display(item));
}
for(const N of [2,3,4,6,7,8,9,10,11,12]){
 const c=periodOpt(N),t=components(c).map(({p,f})=>table(f,p));let p0=t.map(x=>x.mean).reduce(add,zero);
 for(let i=2;i<=N;i++){
  let grad=zero;
  for(let j=2;j<=N;j++){let g0=Number(gcd(BigInt(i),BigInt(j))), a=mul(rat(i-1,2*i),rat(j-1,2*j));
   grad=add(grad,mul(c[j-2],add(a,rat(g0*g0-1,12*i*j))));}
  if(cmp(grad,rat(i-1,2*i)))throw Error("control normal equation");
 }
 if(!(cmp(p0,one)<0n))throw Error("control period score");
}
console.log(JSON.stringify(output,null,2));

function exactMinimumPrefix(N,M){
 let dim=N-1, G=Array.from({length:dim},()=>Array(N).fill(zero));
 for(let n=1;n<=M;n++){
  const A=Array.from({length:dim},(_,j)=>rat(n%(j+2),j+2)), W=w(n);
  for(let i=0;i<dim;i++){
   const a=mul(W,A[i]);G[i][dim]=add(G[i][dim],a);
   for(let j=0;j<dim;j++)G[i][j]=add(G[i][j],mul(a,A[j]));
  }
 }
 const y=G.map(row=>row[dim]);
 for(let i=0;i<dim;i++){
  const p=G[i][i];if(cmp(p,zero)<=0n)throw Error("Gram not positive definite");
  for(let j=i;j<=dim;j++)G[i][j]=div(G[i][j],p);
  for(let k=0;k<dim;k++)if(k!==i){const x=G[k][i];for(let j=i;j<=dim;j++)G[k][j]=sub(G[k][j],mul(x,G[i][j]));}
 }
 const exactC=G.map(row=>row[dim]);
 const L=sub(rat(M,M+1),exactC.map((x,i)=>mul(x,y[i])).reduce(add,zero));
 if(cmp(L,exactPrefix(exactC,M)))throw Error("prefix identity");
 return L;
}
for(const N of [4,8,12]){
 const M=128,f=frozen[N].map(x=>rat(x,denominator)),a=analyze("weighted rounded",f,M),L=exactMinimumPrefix(N,M),U=add(a.pre,a.bounds[1]);
 console.log(JSON.stringify({N,M,minTrueError:[outward(L,true),outward(U,false)],candidateGapUpper:outward(sub(U,L),false),relativeGapUpper:outward(div(sub(U,L),L),false)}));
}

for(const N of [4,8,12]){
 const M=384,f=fit(N,M),a=analyze("weighted rounded",f,M),L=exactMinimumPrefix(N,M),U=add(a.pre,a.bounds[1]);
 console.log(JSON.stringify({N,M,c:f.map(rs),minTrueError:[outward(L,true),outward(U,false)],candidateGapUpper:outward(sub(U,L),false),relativeGapUpper:outward(div(sub(U,L),L),false)}));
}
