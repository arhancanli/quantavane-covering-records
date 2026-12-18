// KK-Q4-13 program B (independent): BigInt-rational geometry of lines in SL2(R); integer recount of Lemma I
// configurations; finite fields: lines of SL2(F_q) built as {g0 + tN}, independent exhaustive minima and validation.
import fs from 'fs';
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(n,d=1n){if(d<0n){n=-n;d=-d}const g=gcd(n,d)||1n;this.n=n/g;this.d=d/g}
 add(o){return new Q(this.n*o.d+o.n*this.d,this.d*o.d)} sub(o){return new Q(this.n*o.d-o.n*this.d,this.d*o.d)}
 mul(o){return new Q(this.n*o.n,this.d*o.d)} div(o){return new Q(this.n*o.d,this.d*o.n)} eq(o){return this.n===o.n&&this.d===o.d} z(){return this.n===0n}}
const q=(n,d=1)=>new Q(BigInt(n),BigInt(d));
let seed=991; const rnd=()=>{seed=(seed*1103515245+12345)%2147483648; return seed/2147483648}; const ri=(a,b)=>a+Math.floor(rnd()*(b-a+1));
// random SL2(Z) matrix as a product of elementary matrices
function sl2(){let m=[[q(1),q(0)],[q(0),q(1)]];for(let k=0;k<4;k++){const t=q(ri(-3,3));const E=k%2?[[q(1),t],[q(0),q(1)]]:[[q(1),q(0)],[t,q(1)]];
 m=[[m[0][0].mul(E[0][0]).add(m[0][1].mul(E[1][0])),m[0][0].mul(E[0][1]).add(m[0][1].mul(E[1][1]))],[m[1][0].mul(E[0][0]).add(m[1][1].mul(E[1][0])),m[1][0].mul(E[0][1]).add(m[1][1].mul(E[1][1]))]]}return m}
// a line through g with direction u w^T requires w ⟂ g^{-1}u ; take w = c * J g^{-1} u, alpha from g w^perp = alpha u
function line(g){const u=[q(ri(-4,4)||1),q(ri(-4,4))]; const gi=[[g[1][1],q(0).sub(g[0][1])],[q(0).sub(g[1][0]),g[0][0]]];
 const v=[gi[0][0].mul(u[0]).add(gi[0][1].mul(u[1])),gi[1][0].mul(u[0]).add(gi[1][1].mul(u[1]))]; const c=q(ri(1,5)*(rnd()<.5?-1:1),ri(1,3));
 const w=[v[1].mul(c),q(0).sub(v[0]).mul(c)]; const wp=[q(0).sub(w[1]),w[0]]; const gw=[g[0][0].mul(wp[0]).add(g[0][1].mul(wp[1])),g[1][0].mul(wp[0]).add(g[1][1].mul(wp[1]))];
 const al=u[0].z()?gw[1].div(u[1]):gw[0].div(u[0]); return {g,u,w,al,N:[u[0].mul(w[0]),u[0].mul(w[1]),u[1].mul(w[0]),u[1].mul(w[1])],G:[g[0][0],g[0][1],g[1][0],g[1][1]]}}
// intersection: minimise over (t,s) exactly: least-squares normal equations, then check residual zero
function meets(A,B){const a=A.N,b=B.N.map(x=>q(0).sub(x)),r=B.G.map((x,i)=>x.sub(A.G[i]));
 const dot=(x,y)=>x.reduce((s,xi,i)=>s.add(xi.mul(y[i])),q(0)); const aa=dot(a,a),ab=dot(a,b),bb=dot(b,b),ar=dot(a,r),brr=dot(b,r);
 const D=aa.mul(bb).sub(ab.mul(ab)); if(D.z()) return null; const t=ar.mul(bb).sub(ab.mul(brr)).div(D), s=aa.mul(brr).sub(ab.mul(ar)).div(D);
 return a.every((ai,i)=>ai.mul(t).add(b[i].mul(s)).eq(r[i]))}
const br=(x,y)=>x[0].mul(y[1]).sub(x[1].mul(y[0]));
let tot=0,mt=0,fail=0,red=0;
for(let k=0;k<3000;k++){let A=line(sl2()),B;
 if(k%2===0){const t=q(ri(-5,5),ri(1,4)); const h=[[A.g[0][0].add(t.mul(A.u[0].mul(A.w[0]))),A.g[0][1].add(t.mul(A.u[0].mul(A.w[1])))],[A.g[1][0].add(t.mul(A.u[1].mul(A.w[0]))),A.g[1][1].add(t.mul(A.u[1].mul(A.w[1])))]]; B=line(h)} else B=line(sl2());
 const m=meets(A,B); if(m===null||br(A.u,B.u).z()||br(A.w,B.w).z()) continue; tot++; mt+=m;
 const c=A.al.mul(B.al).mul(br(A.u,B.u)).eq(br(A.w,B.w)); fail+=(c!==m); const cr=A.al.div(B.al).mul(br(A.u,B.u)).eq(br(A.w,B.w)); red+=(cr!==m)}
console.log(`RESULT B1 criterion pairs=${tot} meeting=${mt} fails=${fail} red_ratio_fails=${red}`);
// B2: recount Lemma I for A's adversary configurations (integer arithmetic)
const RA=JSON.parse(fs.readFileSync('sk_a_out.json')); const rec=[];
for(const [Ns,K] of Object.entries(RA.adv_configs)){const N=+Ns,M=N;let c=0;
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let i2=0;i2<N;i2++)for(let j2=0;j2<N;j2++){if(i===i2&&j===j2)continue; if(Math.abs(K[i][j]*K[i2][j2]*(i2-i)-M*M*(j2-j))<=M*M)c++}
 const a=RA.part2.find(r=>r.N===N).adversary[0]; rec.push(`N=${N}:${c}${c===a?'=':'!='}A`)}
console.log('RESULT B2 recount', rec.join(' '));
// B3: SL2(F_q) lines as {g0 + tN}; directions = projective classes of nonzero rank-1 N
function fq(p){const pts=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++)if(((a*d-b*c)%p+p)%p===1)pts.push([a,b,c,d]);
 const key=x=>x.join(','); const idx=new Map(pts.map((x,i)=>[key(x),i])); const lines=new Map(), seen=new Set();
 for(const g of pts)for(let n0=0;n0<p;n0++)for(let n1=0;n1<p;n1++)for(let n2=0;n2<p;n2++)for(let n3=0;n3<p;n3++){
  if(!(n0|n1|n2|n3)) continue; if(((n0*n3-n1*n2)%p+p)%p) continue; const S=[];let ok=true;
  for(let t=0;t<p;t++){const h=[(g[0]+t*n0)%p,(g[1]+t*n1)%p,(g[2]+t*n2)%p,(g[3]+t*n3)%p]; const i=idx.get(key(h)); if(i===undefined){ok=false;break} S.push(i)}
  if(!ok) continue; S.sort((x,y)=>x-y); const sk=S.join(','); if(seen.has(sk)) continue; seen.add(sk);
  // normalise direction: scale so first nonzero entry is 1
  const nz=[n0,n1,n2,n3].find(x=>x); let inv=1; while((nz*inv)%p!==1) inv++; const dk=[n0,n1,n2,n3].map(x=>(x*inv)%p).join(',');
  if(!lines.has(dk)) lines.set(dk,[]); lines.get(dk).push(S)}
 return {pts,lines,idx}}
const RF=fs.existsSync('sk_a_fq_sets.json')?JSON.parse(fs.readFileSync('sk_a_fq_sets.json')):{};
for(const p of [2,3,5,7]){const {pts,lines,idx}=fq(p); const dirs=[...lines.keys()]; const per=dirs.map(d=>lines.get(d).length);
 let msg=`q=${p} points=${pts.length} directions=${dirs.length} lines_per_dir=${Math.min(...per)}..${Math.max(...per)}`;
 if(p<=3){let best=1e9; const k=p-1, D=dirs.length; const tot=k**D; for(let m=0;m<tot;m++){let x=m;const U=new Set();for(const d of dirs){const L=lines.get(d)[x%k];x=Math.floor(x/k);for(const i of L)U.add(i)} if(U.size<best)best=U.size} msg+=` exhaustive_min=${best}`}
 // red: a set missing one direction must be flagged as non-Kakeya by the validator below
 const validate=(chosen)=>{const used=new Map(); for(const L of chosen){const sk=[...L].sort((x,y)=>x-y).join(','); let dd=null; for(const d of dirs) if(lines.get(d).some(S=>S.join(',')===sk)) dd=d; if(dd===null) return 'not-a-line'; used.set(dd,(used.get(dd)||0)+1)} return dirs.every(d=>used.get(d)===1)?'ok':'bad-directions'};
 if(RF[p]){const chosen=RF[p].lines.map(L=>L.map(m=>idx.get(m.join(',')))); const U=new Set(chosen.flat()); msg+=` A_set_union=${U.size} A_set_valid=${validate(chosen)} red_missing_dir=${validate(chosen.slice(1))}`;
}
 if(p>3){  // randomized local search upper bound (must never beat the solver optimum)
  let bestLS=1e9; for(let rs=0;rs<30;rs++){const ch=dirs.map(()=>ri(0,p-2)); const cnt=new Int32Array(pts.length); const add=(d,a,s)=>{for(const i of lines.get(d)[a])cnt[i]+=s};
   dirs.forEach((d,i)=>add(d,ch[i],1)); let imp=true; while(imp){imp=false; for(let i=0;i<dirs.length;i++){const d=dirs[i]; add(d,ch[i],-1); let ba=ch[i],bc=1e9; for(let a=0;a<p-1;a++){let c=0;for(const x of lines.get(d)[a]) if(cnt[x]===0)c++; if(c<bc){bc=c;ba=a}} if(ba!==ch[i])imp=true; ch[i]=ba; add(d,ba,1)}}
   let u=0; for(const c of cnt) if(c>0)u++; if(u<bestLS)bestLS=u} msg+=` localsearch_best=${bestLS}`}
 console.log(msg)}
console.log('RESULT B done');
