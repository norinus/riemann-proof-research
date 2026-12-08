// Exact finite BigInt checks; formal additive weights, not analytic estimates.
function runChecks() {
  const assert=(b,m)=>{if(!b)throw Error(m)};
  function arith(n) {
    const mu=Array(n+1).fill(0n), w=Array(n+1).fill(0n), primes=[];
    mu[1]=1n;
    for(let k=2;k<=n;k++){
      let p=2;while(k%p!==0)p++;
      if(p===k)primes.push(p);
      const d=k/p;mu[k]=d%p===0?0n:-mu[d];w[k]=w[d]+BigInt(p);
    }
    return {mu,w,primes};
  }
  function det(M){
    if(!M.length)return 1n;
    return M[0].reduce((s,a,i)=>s+(i%2?-1n:1n)*a*det(M.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);
  }
  function vand(xs){
    let v=1n;for(let i=0;i<xs.length;i++)for(let j=i+1;j<xs.length;j++)v*=xs[j]-xs[i];return v;
  }
  let hyperbola=0,boundary=0,jumps=0,moments=0;
  const {mu,w}=arith(128);
  for(let j=0;j<=8;j++){
    const a=mu.map((v,k)=>v*w[k]**BigInt(j)), A=[0n];
    for(let k=1;k<=128;k++)A.push(A[k-1]+a[k]);
    for(let x=1;x<=128;x++){
      const h=Math.floor(Math.sqrt(x));let direct=0n,split=-BigInt(h)*A[h];
      for(let d=1;d<=x;d++)direct+=a[d]*BigInt(Math.floor(x/d));
      for(let d=1;d<=h;d++)split+=a[d]*BigInt(Math.floor(x/d))+A[Math.floor(x/d)];
      assert(direct===split,"hyperbola");hyperbola++;
    }
  }
  for(const y of [5,7,11,13]){
    const {mu,w,primes}=arith(2*y);
    let ds=[[1n,1n,0n]],Q=1n;
    for(const p of primes.filter(p=>p<=y)){
      const b=BigInt(p);ds=ds.concat(ds.map(([d,m,z])=>[d*b,-m,z+b]));Q*=b;
    }
    const D=2n*Q;
    for(let j=0;j<=8;j++){
      // Formal additive integer weights stand in for logarithms.
      const P=z=>2n-3n*z+z**BigInt(j);
      const t=ds.reduce((s,[d,m,z])=>s+m*P(z)*(D/d),0n)-2n; // correction 1 at Q
      let previous= D;
      for(let n=1;n<2*y;n++){
        const N=BigInt(n);
        const direct=D+ds.reduce((s,[d,m,z])=>s+m*P(z)*(N%d)*(D/d),0n)-2n*N;
        let T=0n;
        for(let d=1;d<=n;d++)T+=mu[d]*P(w[d])*BigInt(Math.floor(n/d));
        const B=primes.filter(p=>y<p&&p<=n).reduce((s,p)=>s+P(BigInt(p)),0n);
        assert(direct===D+t*N-D*T-D*B,"boundary");boundary++;
        if(n<=y&&primes.includes(n)){
          assert(direct-previous===t+D*(P(N)-P(0n)),"prime jump");jumps++;
        }
        previous=direct;
      }
    }
  }
  for(let m=0;m<=5;m++){
    const blocks=Array.from({length:m+1},(_,i)=>[[BigInt(3*i+1),2n],[BigInt(3*i+2),3n]]);
    const M=blocks.map(b=>Array.from({length:m+1},(_,j)=>b.reduce((s,[x,v])=>s+v*x**BigInt(j),0n)));
    let sum=0n;
    function walk(i,xs,weight){
      if(i===blocks.length){sum+=weight*vand(xs);return;}
      for(const [x,v] of blocks[i])walk(i+1,xs.concat(x),weight*v);
    }
    walk(0,[],1n);
    const C=M.map((r,i)=>r.map((_,j)=>M.slice(0,i+1).reduce((s,row)=>s+row[j],0n)));
    assert(sum>0n&&det(M)===sum&&det(C)===sum,"moment determinant");moments++;
  }
  return {hyperbola,boundary,jumps,moments};
}
console.log(JSON.stringify(runChecks()));
