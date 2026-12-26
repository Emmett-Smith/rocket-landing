/* The landing planner: a second-order cone program solved from scratch, many times a second.
   Choose the push u(t) (thrust per kg) at N+1 moments so the rocket stops on the deck using the least fuel, subject to
     |u| <= s,  low/m <= s <= high/m,  part of u along a chosen axis >= cos(lean limit) * s.
   The axis is straight up near the deck and straight back along the path while the air is still strong.
   The awkward rule is "the engine cannot go below 40%", which is not convex. Swapping |u| for the slack s makes it convex and,
   for this problem, the answer still obeys the original rule (Acikmese and Ploen, 2007). Air drag and the backwards side push of
   the air are taken from the previous plan and the problem is solved again (successive convexification). */
(function(root,make){ if(typeof module==="object"&&module.exports) module.exports=make(); else root.Planner=make(); })(typeof self!=="undefined"?self:this,function(){
"use strict";
/* solve A x = b for symmetric positive definite A (n x n, row major), in place */
function cholSolve(A,b,n){
 for(let j=0;j<n;j++){ let d=A[j*n+j]; for(let k=0;k<j;k++) d-=A[j*n+k]*A[j*n+k]; if(!(d>0)) return false; d=Math.sqrt(d); A[j*n+j]=d;
  for(let i=j+1;i<n;i++){ let s=A[i*n+j]; const a=i*n,c=j*n; for(let k=0;k<j;k++) s-=A[a+k]*A[c+k]; A[a+j]=s/d; } }
 for(let i=0;i<n;i++){ let s=b[i]; for(let k=0;k<i;k++) s-=A[i*n+k]*b[k]; b[i]=s/A[i*n+i]; }
 for(let i=n-1;i>=0;i--){ let s=b[i]; for(let k=i+1;k<n;k++) s-=A[k*n+i]*b[k]; b[i]=s/A[i*n+i]; }
 return true; }
/* One convex problem. P: {N,tf,r0,v0,rT,vT, gain[k], off[k] ([x,y,z] acceleration not from thrust), gs[k] ([x,y] acceleration per unit of s), lo[k], hi[k], cos[k], ax[k] (unit axis the push must stay near), smooth, now, hold (start near the push it already has) }
   Barrier method with Newton steps. x = [ux,uy,uz,s] per node, scaled by S. */
function solve(P){
 const N=P.N,M=N+1,n=4*M,dt=P.tf/N,S=P.scale||10,x=new Float64Array(n);
 for(let k=0;k<M;k++){ const mid=(P.lo[k]+P.hi[k])/2; for(let a=0;a<3;a++) x[4*k+a]=mid*(1+P.cos[k])/2/S*P.ax[k][a]; x[4*k+3]=mid/S; }
 // final speed and place are linear in u: v = v0 + sum wv a, r = r0 + v0 tf + sum wr a, with u linear between nodes
 const wv=new Float64Array(M),wr=new Float64Array(M);
 for(let j=0;j<N;j++){ const left=P.tf-(j+1)*dt; wv[j]+=dt/2; wv[j+1]+=dt/2; wr[j]+=dt*dt/3+left*dt/2; wr[j+1]+=dt*dt/6+left*dt/2; }
 const cv=[0,0,0],cr=[0,0,0]; for(let a=0;a<3;a++){ cv[a]=P.v0[a]-P.vT[a]; cr[a]=P.r0[a]+P.v0[a]*P.tf-P.rT[a]; for(let k=0;k<M;k++){ cv[a]+=wv[k]*P.off[k][a]; cr[a]+=wr[k]*P.off[k][a]; } }
 const g=(k,a)=>a<2?P.gain[k]:1, h=(k,a)=>a<2&&P.gs?P.gs[k][a]:0, Wr=P.Wr||4, Wv=P.Wv||40, sm=P.smooth, qe=P.even||0; // even: weight on squared push, which spreads the braking out
 const H=new Float64Array(n*n),q=new Float64Array(n),m=4*M; // four barriers per node
 const obj=(x,t)=>{ let f=0,b=0; for(let k=0;k<M;k++){ const o=4*k,ux=x[o]*S,uy=x[o+1]*S,uz=x[o+2]*S,s=x[o+3]*S;
   const c1=s*s-ux*ux-uy*uy-uz*uz,c2=s-P.lo[k],c3=P.hi[k]-s,e=P.ax[k],c4=ux*e[0]+uy*e[1]+uz*e[2]-P.cos[k]*s; if(!(c1>0&&s>0&&c2>0&&c3>0&&c4>0)) return Infinity;
   b-=Math.log(c1)+Math.log(c2)+Math.log(c3)+Math.log(c4); f+=(s+qe*s*s)*dt*(k===0||k===N?.5:1);
   if(k<N) for(let a=0;a<3;a++){ const d=(x[o+4+a]-x[o+a])*S; f+=sm*d*d/dt; } }
  if(P.now) for(let a=0;a<2;a++) f+=P.hold*(x[a]*S-P.now[a])**2;
  for(let a=0;a<3;a++){ let ev=cv[a],er=cr[a]; for(let k=0;k<M;k++){ const w=(x[4*k+a]*g(k,a)+x[4*k+3]*h(k,a))*S; ev+=wv[k]*w; er+=wr[k]*w; } f+=Wr*er*er+Wv*ev*ev; }
  return t*f+b; };
 let t=.02,it=0,stop=false; const tEnd=P.tEnd||40;
 for(;;){
  for(let inner=0;inner<12;inner++){ it++;
   H.fill(0); q.fill(0);
   for(let k=0;k<M;k++){ const o=4*k,u=[x[o]*S,x[o+1]*S,x[o+2]*S],s=x[o+3]*S,c1=s*s-u[0]*u[0]-u[1]*u[1]-u[2]*u[2],c2=s-P.lo[k],c3=P.hi[k]-s,e=P.ax[k],c4=u[0]*e[0]+u[1]*e[1]+u[2]*e[2]-P.cos[k]*s,y4=[-e[0],-e[1],-e[2],P.cos[k]],z=[-2*u[0],-2*u[1],-2*u[2],2*s];
    for(let i=0;i<4;i++){ q[o+i]+=y4[i]/c4-z[i]/c1; for(let j=0;j<4;j++) H[(o+i)*n+o+j]+=z[i]*z[j]/(c1*c1)+y4[i]*y4[j]/(c4*c4); H[(o+i)*n+o+i]-=(i<3?-2:2)/c1; }
    q[o+3]+=t*dt*(1+2*qe*s)*(k===0||k===N?.5:1)-1/c2+1/c3;
    H[(o+3)*n+o+3]+=2*t*qe*dt*(k===0||k===N?.5:1)+1/(c2*c2)+1/(c3*c3);
    if(k<N) for(let a=0;a<3;a++){ const d=x[o+4+a]*S-u[a],w=2*t*sm/dt; q[o+4+a]+=w*d; q[o+a]-=w*d; H[(o+a)*n+o+a]+=w; H[(o+4+a)*n+o+4+a]+=w; H[(o+a)*n+o+4+a]-=w; H[(o+4+a)*n+o+a]-=w; } }
   for(let a=0;a<3;a++){ let ev=cv[a],er=cr[a]; for(let k=0;k<M;k++){ const w=(x[4*k+a]*g(k,a)+x[4*k+3]*h(k,a))*S; ev+=wv[k]*w; er+=wr[k]*w; }
    for(let k=0;k<M;k++) for(let b=0;b<(a<2&&P.gs?2:1);b++){ const ck=b?h(k,a):g(k,a),i=4*k+(b?3:a); q[i]+=2*t*ck*(Wr*er*wr[k]+Wv*ev*wv[k]);
     for(let l=0;l<M;l++){ const c=2*t*ck*(Wr*wr[k]*wr[l]+Wv*wv[k]*wv[l]); H[i*n+4*l+a]+=c*g(l,a); if(a<2&&P.gs) H[i*n+4*l+3]+=c*h(l,a); } } }
   if(P.now) for(let a=0;a<2;a++){ q[a]+=2*t*P.hold*(x[a]*S-P.now[a]); H[a*n+a]+=2*t*P.hold; }
   const d=new Float64Array(n); for(let i=0;i<n;i++) d[i]=-q[i];
   if(!cholSolve(H,d,n)) { stop=true; break; } // out of floating-point precision: what we have is already close
   let dec=0; for(let i=0;i<n;i++) dec-=q[i]*d[i]; if(dec<1e-2) break;
   let a=1; const f0=obj(x,t),y=new Float64Array(n); for(;;){ for(let i=0;i<n;i++) y[i]=x[i]+a*d[i]/S; const f=obj(y,t); if(f<=f0-.1*a*dec) break; a*=.6; if(a<1e-9) break; }
   if(a<1e-9) break; x.set(y); }
  if(stop||t>=tEnd) break; t=Math.min(t*20,tEnd); }
 const u=[],s=[]; let fuel=0,even=0; for(let k=0;k<M;k++){ u.push([x[4*k]*S,x[4*k+1]*S,x[4*k+2]*S]); s.push(x[4*k+3]*S); {const w=dt*(k===0||k===N?.5:1);fuel+=s[k]*w;even+=s[k]*s[k]*w;} }
 let er=0,ev=0; for(let a=0;a<3;a++){ let e1=cr[a],e2=cv[a]; for(let k=0;k<M;k++){ const w=u[k][a]*g(k,a)+s[k]*h(k,a); e1+=wr[k]*w; e2+=wv[k]*w; } er+=e1*e1; ev+=e2*e2; }
 return {u,s,dt,tf:P.tf,fuel,even,missR:Math.sqrt(er),missV:Math.sqrt(ev),gap:m/t,iterations:it}; }
return {solve,cholSolve};
});
