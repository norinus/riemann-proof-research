// Research 056: integer interval Simpson certificates; no RH assumption.
function research056(N=256,K=6){
 if(!Number.isSafeInteger(N)||N<1||N>4096||!Number.isSafeInteger(K)||K<2||K>10)throw Error("unsupported grid or order");
 const S=1n<<128n, Z=[0n,0n], one=[S,S];
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b), ceil=(a,b)=>-floor(-a,b);
 const q=(a,b=1n)=>[floor(BigInt(a)*S,BigInt(b)),ceil(BigInt(a)*S,BigInt(b))];
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b));
 const mul=(a,b)=>{let v=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [floor(v.reduce((x,y)=>x<y?x:y),S),ceil(v.reduce((x,y)=>x>y?x:y),S)]};
 const div=(a,b)=>{if(b[0]<=0n)throw Error("positive denominator required");return mul(a,[floor(S*S,b[1]),ceil(S*S,b[0])])};
 const scale=(a,n)=>mul(a,q(n)), pow=(a,k)=>{let r=one;while(k--)r=mul(r,a);return r}, absmax=a=>(-a[0]>a[1]?-a[0]:a[1]);
 const fact=n=>{let r=1n;for(let i=2;i<=n;i++)r*=BigInt(i);return r}, binom=(n,k)=>fact(n)/fact(k)/fact(n-k);
 function expPos(a,negative=false){if(a[0]<0n)throw Error("nonnegative argument required");let k=0,b=a;while(b[1]>S){b=[floor(b[0],2n),ceil(b[1],2n)];k++}let term=one,r=one;for(let j=1;j<=40;j++){term=div(mul(term,b),q(j));r=add(r,term)}r[1]+=q(2n,fact(41))[1];if(negative)r=div(one,r);while(k--)r=mul(r,r);return r}
 function atanInv(m){let r=Z;for(let j=0;j<64;j++){let v=q(1n,BigInt(2*j+1)*BigInt(m)**BigInt(2*j+1));r=add(r,j%2?neg(v):v)}return [r[0],r[1]+q(1n,129n*BigInt(m)**129n)[1]]}
 const pi=sub(scale(atanInv(5),16),scale(atanInv(239),4));
 const pol=[[0n,-12n,8n].map(x=>q(x))];
 for(let r=1;r<=4;r++){let p=pol[r-1],v=Array.from({length:p.length+1},()=>Z);for(let i=0;i<p.length;i++){v[i]=add(v[i],mul(p[i],q(1+4*i,2)));v[i+1]=sub(v[i+1],scale(p[i],2))}pol.push(v)}
 const horner=(p,x)=>p.reduceRight((a,b)=>add(mul(a,x),b),Z);
 function kernels(t,der){let ex=expPos(scale(t,2)), et=expPos(mul(t,q(1,2))), out=Array.from({length:der+1},()=>Z);for(let n=1;n<=8;n++){let x=scale(mul(pi,ex),n*n), common=mul(et,expPos(x,true));for(let j=0;j<=der;j++)out[j]=add(out[j],mul(common,horner(pol[j],x)))}return out}
 function moments(t,kern){return Array.from({length:K+1},(_,k)=>mul(pow(t,2*k),kern))}
 let totals=Array.from({length:K+1},()=>Z), h=q(3,N), error=Array.from({length:K+1},()=>0n);
 let left=q(0),fl=moments(left,kernels(left,0)[0]);
 for(let i=0;i<N;i++){let right=q(3*(i+1),N),mid=q(3*(2*i+1),2*N),ti=[left[0],right[1]];
 let fm=moments(mid,kernels(mid,0)[0]),fr=moments(right,kernels(right,0)[0]),kd=kernels(ti,4);
 for(let k=0;k<=K;k++){let l=2*k;totals[k]=add(totals[k],div(mul(h,add(add(fl[k],scale(fm[k],4)),fr[k])),q(6)));let f4=Z;for(let j=0;j<=Math.min(4,l);j++)f4=add(f4,scale(mul(pow(ti,l-j),kd[4-j]),binom(4,j)*fact(l)/fact(l-j)));error[k]+=div(mul(pow(h,5),[0n,absmax(f4)]),q(2880))[1]}
 left=right;fl=fr;
 }
 const gamma=totals.map((v,k)=>{let tail=mul(scale(add(q(1n,1n<<80n),q(1n,1n<<149n)),24),div(q(fact(2*k)),pow(q(5,2),2*k+1)));return mul([v[0]-error[k],v[1]+error[k]+tail[1]],q(fact(k),fact(2*k)))});
 function evalJ(d,n,x){let p=Array.from({length:d+1},(_,i)=>scale(gamma[n+i],binom(d,i)));return horner(p,x)}
 const tests=[];for(let d=2;d<=4;d++)for(let n=0;n+d<=K;n++){let prev=0,points=[];for(let x=-300;x<=0;x++){let v=evalJ(d,n,q(x)),s=v[0]>0n?1:v[1]<0n?-1:0;if(s&&s!==prev){points.push([x,s]);prev=s}}tests.push({d,n,points,certified:gamma[n+d][0]>0n&&points.length===d+1})}
 const show=a=>a.map(v=>Number(v)/Number(S));
 return {N,K,pi:show(pi),gamma:gamma.map(show),exact:gamma.map(a=>a.map(String)),tests,certified:tests.filter(x=>x.certified).length}
}
if(typeof module!=="undefined")module.exports={research056};
if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(research056(Number(process.argv[2]||256)),null,2));
