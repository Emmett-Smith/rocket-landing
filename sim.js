/* Rocket landing: rigid-body physics, noisy sensors, an 18-state Kalman filter, guidance and control.
   One file, no libraries. The web page and the Monte Carlo runs use exactly this code. Units: m, s, kg, N, rad. World z is up. */
(function(root,make){ if(typeof module==="object"&&module.exports) module.exports=make(); else root.Rocket=make(); })(typeof self!=="undefined"?self:this,function(){
"use strict";
const G=9.80665, D2R=Math.PI/180;
/* ---------- small maths ---------- */
const V={add:(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]],sub:(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]],mul:(a,s)=>[a[0]*s,a[1]*s,a[2]*s],dot:(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],
 cross:(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],len:a=>Math.hypot(a[0],a[1],a[2]),unit:a=>{const n=Math.hypot(a[0],a[1],a[2])||1;return[a[0]/n,a[1]/n,a[2]/n];}};
const clamp=(x,a,b)=>x<a?a:x>b?b:x;
const Q={ // quaternion w,x,y,z, body to world
 mul:(a,b)=>[a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]],
 unit:q=>{const n=Math.hypot(q[0],q[1],q[2],q[3]);return q.map(x=>x/n);},inv:q=>[q[0],-q[1],-q[2],-q[3]],
 rotvec:r=>{const a=V.len(r);if(a<1e-9)return[1,r[0]/2,r[1]/2,r[2]/2];const s=Math.sin(a/2)/a;return[Math.cos(a/2),r[0]*s,r[1]*s,r[2]*s];},
 mat:q=>{const[w,x,y,z]=q;return[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y),2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x),2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)];},
 fromTo:(a,b)=>{const c=V.cross(a,b),d=1+V.dot(a,b);return d<1e-6?[0,1,0,0]:Q.unit([d,c[0],c[1],c[2]]);}};
const rot=(M,v)=>[M[0]*v[0]+M[1]*v[1]+M[2]*v[2],M[3]*v[0]+M[4]*v[1]+M[5]*v[2],M[6]*v[0]+M[7]*v[1]+M[8]*v[2]];
const rotT=(M,v)=>[M[0]*v[0]+M[3]*v[1]+M[6]*v[2],M[1]*v[0]+M[4]*v[1]+M[7]*v[2],M[2]*v[0]+M[5]*v[1]+M[8]*v[2]];
function rng(seed){let s=seed>>>0,spare=null;const u=()=>{s=(s+0x6D2B79F5)|0;let t=Math.imul(s^(s>>>15),1|s);t=(t+Math.imul(t^(t>>>7),61|t))^t;return((t^(t>>>14))>>>0)/4294967296;};
 const n=()=>{if(spare!==null){const v=spare;spare=null;return v;}let a,b,r;do{a=2*u()-1;b=2*u()-1;r=a*a+b*b;}while(r>=1||r===0);const f=Math.sqrt(-2*Math.log(r)/r);spare=b*f;return a*f;};return{u,n,n3:s=>[n()*s,n()*s,n()*s]};}
/* ---------- vehicle: round numbers for a generic orbital-class booster, not any real one ---------- */
const CAR={dry:25000,fuel:9000,len:42,cg:15,dia:3.7,Tmax:845e3,minThr:.4,isp:282,gimbal:7*D2R,gimbalRate:20*D2R,thrTau:.25,gimTau:.05,Ca:.95,CNa:1.6,cross:.6,cpUp:3,finUp:26,finArea:4.5,finCL:.55,rcs:40e3};
const K={keep:1.5,dec:12,tau:1,lead:.4,n:2,early:2,tmin:4,brake:1.4,kv:.8,kw:1.8,ki:.2,l0:11,l1:28,l2:11,h2:6};
const LIMIT={down:4,side:2,tilt:6*D2R,pad:20};
const rho=h=>1.225*Math.exp(-Math.max(h,0)/8500);
/* ---------- Kalman filter: position, velocity, attitude error, accelerometer bias, gyro bias, GPS drift ---------- */
const N=18;
class Filter{
 constructor(p,v,q,s){this.p=p.slice();this.v=v.slice();this.q=q.slice();this.ba=[0,0,0];this.bg=[0,0,0];this.gd=[0,0,0];this.s=s;this.P=new Float64Array(N*N);this.rej=0;
  const d=[s.p0,s.p0,s.p0,s.v0,s.v0,s.v0,s.th0,s.th0,s.th0,s.ba0,s.ba0,s.ba0,s.bg0,s.bg0,s.bg0,s.gd,s.gd,s.gd];d.forEach((x,i)=>this.P[i*N+i]=x*x);this.A=new Float64Array(N*N);this.B=new Float64Array(N*N);}
 predict(f,w,dt){const s=this.s,a=V.sub(f,this.ba),o=V.sub(w,this.bg),R=Q.mat(this.q),acc=rot(R,a);acc[2]-=G;
  for(let i=0;i<3;i++){this.p[i]+=this.v[i]*dt+.5*acc[i]*dt*dt;this.v[i]+=acc[i]*dt;this.gd[i]*=1-dt/s.gdTau;}
  this.q=Q.unit(Q.mul(this.q,Q.rotvec(V.mul(o,dt))));
  // F = I + dt * [...]; stored as sparse rows
  const S=[0,-a[2],a[1],a[2],0,-a[0],-a[1],a[0],0],W=[0,-o[2],o[1],o[2],0,-o[0],-o[1],o[0],0],F=[];
  for(let i=0;i<3;i++)F.push([[i,1],[i+3,dt]]);
  for(let i=0;i<3;i++){const r=[[i+3,1]];for(let j=0;j<3;j++){let k=0;for(let m=0;m<3;m++)k+=R[i*3+m]*S[m*3+j];r.push([6+j,-k*dt],[9+j,-R[i*3+j]*dt]);}F.push(r);}
  for(let i=0;i<3;i++){const r=[];for(let j=0;j<3;j++)r.push([6+j,(i===j?1:0)-W[i*3+j]*dt]);r.push([12+i,-dt]);F.push(r);}
  for(let i=9;i<15;i++)F.push([[i,1]]);for(let i=15;i<18;i++)F.push([[i,1-dt/s.gdTau]]);
  const P=this.P,A=this.A;for(let i=0;i<N;i++)for(let j=0;j<N;j++){let k=0;for(const[m,x]of F[i])k+=x*P[m*N+j];A[i*N+j]=k;}
  for(let i=0;i<N;i++)for(let j=i;j<N;j++){let k=0;for(const[m,x]of F[j])k+=x*A[i*N+m];P[i*N+j]=P[j*N+i]=k;}
  const q=[0,s.an*s.an*dt,s.gn*s.gn*dt,s.aw*s.aw*dt,s.gw*s.gw*dt,2*s.gd*s.gd/s.gdTau*dt];for(let b=0;b<6;b++)for(let i=0;i<3;i++)P[(b*3+i)*N+b*3+i]+=q[b];}
 /* one scalar measurement: H is a list of [index, value] */
 update(H,innov,r,gate){const P=this.P,K=new Float64Array(N);let S=r;for(let i=0;i<N;i++){let k=0;for(const[m,x]of H)k+=P[i*N+m]*x;K[i]=k;}for(const[m,x]of H)S+=x*K[m];
  if(gate&&innov*innov>gate*gate*S){this.rej++;return false;}
  for(let i=0;i<N;i++)for(let j=i;j<N;j++)P[i*N+j]=P[j*N+i]=P[i*N+j]-K[i]*K[j]/S;
  const d=K.map(k=>k*innov/S);for(let i=0;i<3;i++){this.p[i]+=d[i];this.v[i]+=d[3+i];this.ba[i]+=d[9+i];this.bg[i]+=d[12+i];this.gd[i]+=d[15+i];}
  this.q=Q.unit(Q.mul(this.q,Q.rotvec([d[6],d[7],d[8]])));return true;}
 gps(z,vz,rp,rv){for(let i=0;i<3;i++){this.update([[i,1],[15+i,1]],z[i]-this.p[i]-this.gd[i],rp[i]*rp[i],6);this.update([[3+i,1]],vz[i]-this.v[i],rv*rv,6);}}
 radar(z,r){const R=Q.mat(this.q),c=-CAR.cg;/* base height = p + R*(0,0,-cg); its slope with attitude error is -R[e]x */
  this.update([[2,1],[6,-R[7]*c],[7,R[6]*c]].map(([i,x])=>[i,x]),z-(this.p[2]+R[8]*c),r*r,6);}
 /* squared error in units of the filter's own uncertainty, first n states; should average n */
 nees(p,v){const e=[...V.sub(p,this.p),...V.sub(v,this.v)],n=6,M=[];for(let i=0;i<n;i++){M.push([]);for(let j=0;j<n;j++)M[i].push(this.P[i*N+j]);M[i].push(e[i]);}
  for(let i=0;i<n;i++){let b=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][i])>Math.abs(M[b][i]))b=k;[M[i],M[b]]=[M[b],M[i]];for(let k=0;k<n;k++)if(k!==i){const f=M[k][i]/M[i][i];for(let j=i;j<=n;j++)M[k][j]-=f*M[i][j];}}
  let s=0;for(let i=0;i<n;i++)s+=e[i]*M[i][n]/M[i][i];return s;}
}
const SENS={an:.03,gn:.0006,aw:.0008,gw:2e-5,ba0:.08,bg0:.002,p0:6,v0:.6,th0:.008,gd:1.8,gdTau:60,gpsHz:10,gp:[.8,.8,1.4],gv:.12,radarHz:25,radarMax:1500,radarN:.25,radarFrac:.004};
/* ---------- one flight ---------- */
class Flight{
 constructor(o={}){this.o=Object.assign({seed:1,nav:"kalman",wind:6,gust:1.5,faults:{},disperse:1},o);const r=this.r=rng(this.o.seed*7919+13),k=this.o.disperse;this.t=0;this.dt=.01;this.n=0;
  this.fuel=CAR.fuel*(1+k*.03*r.n());this.thrustScale=1+k*.015*r.n();this.dragScale=1+k*.08*r.n();
  const h=5200+k*60*r.n(),vz=-(245+k*4*r.n()),miss=[k*45*r.n(),k*45*r.n()],vh=[k*7*r.n()+9,k*7*r.n()-5],tf=h/(-vz)*1.35;
  this.p=[miss[0]-vh[0]*tf*.72,miss[1]-vh[1]*tf*.72,h];this.v=[vh[0],vh[1],vz];this.q=Q.fromTo([0,0,1],V.unit(V.mul(this.v,-1)));this.q=Q.unit(Q.mul(this.q,Q.rotvec(r.n3(.01*k))));this.w=r.n3(.004*k);
  const a=r.u()*2*Math.PI;this.wdir=[Math.cos(a),Math.sin(a),0];this.g=[0,0,0];
  this.thr=0;this.gim=[0,0];this.on=false;this.lit=0;this.cut=false;this.done=false;this.result=null;this.cmd={thr:0,gim:[0,0],fin:[0,0],aim:[0,0,1]};this.phase="Coast";this.fin=[0,0];
  const s=SENS;this.ba=r.n3(s.ba0);this.bg=r.n3(s.bg0);this.gd=r.n3(s.gd);const p0=V.add(this.p,r.n3(s.p0)),v0=V.add(this.v,r.n3(s.v0)),q0=Q.unit(Q.mul(this.q,Q.rotvec(r.n3(s.th0))));
  this.push=[0,0];this.eff=1;this.lag=[0,0];this.kf=new Filter(p0,v0,q0,s);this.raw={p:p0.slice(),v:v0.slice(),q:q0.slice(),radar:null,radarT:-9};this.spec=[0,0,0];this.maxQ=0;this.neesSum=0;this.neesN=0;}
 mass(){return CAR.dry+Math.max(this.fuel,0);}
 fault(n){const f=this.o.faults[n];return f!==undefined&&f!==null&&this.base()<=f;} // each fault begins below a set height
 base(){return this.p[2]-CAR.cg*Q.mat(this.q)[8];}
 windAt(h){const x=Math.pow(clamp(h,1,6000)/10,.16)*this.o.wind;let w=V.mul(this.wdir,x);if(this.fault("gust"))w=V.add(w,V.mul([-this.wdir[1],this.wdir[0],0],14));return V.add(w,this.g);}
 nav(){ // what guidance is allowed to believe
  if(this.o.nav==="truth")return{p:this.p,v:this.v,q:this.q,w:this.w};
  const w=V.sub(this.gyro||[0,0,0],this.o.nav==="kalman"?this.kf.bg:[0,0,0]);
  if(this.o.nav==="kalman")return{p:this.kf.p,v:this.kf.v,q:this.kf.q,w};
  const r=this.raw,p=r.p.slice();if(r.radar!==null&&this.t-r.radarT<.2)p[2]=r.radar+CAR.cg*Q.mat(r.q)[8];return{p,v:r.v,q:r.q,w};}
 guide(){const s=this.nav(),R=Q.mat(s.q),up=[R[2],R[5],R[8]],m=this.mass(),h=s.p[2]-CAR.cg*R[8],vz=s.v[2],vf=-1.2;let aim,thr=0;
  // Leaning works backwards at high speed. Thrust pushes the way the nose leans, but air hitting the falling body pushes the other way,
  // and at high speed the air wins. side() adds both up for a given lean; lean() searches it for the lean that gives the push we want.
  const spd=V.len(s.v),qv=.5*rho(h)*spd*spd,A0=Math.PI/4*CAR.dia*CAR.dia,ax=qv*CAR.Ca*A0,path=[0,1].map(i=>-s.v[i]/Math.max(-vz,1));
  const side=(i,x,T)=>{const al=x-path[i];return((T+ax)*x-qv*(A0*CAR.CNa+Math.abs(al)*CAR.dia*CAR.len*CAR.cross)*al)/m;};
  const lean=(c,T,lim)=>{const o=[0,0,1],n=16;for(let i=0;i<2;i++){let best=1e9;const mid=T>0?0:path[i],want=c[i]-this.push[i];
    for(let k=-n;k<=n;k++){const x=mid+lim*k/n,e=Math.abs(side(i,x,T)-want)+K.keep*Math.abs(x-this.cmd.aim[i]);if(e<best){best=e;o[i]=x;}}}
   const l=Math.hypot(o[0],o[1]);if(T>0&&l>lim){o[0]*=lim/l;o[1]*=lim/l;}return V.unit(o);};
  // Wind is not measured: whatever sideways push the model does not explain is learned here and cancelled.
  if(this.acc){const T0=this.thr*CAR.Tmax,am=rot(R,this.acc);this.am=this.am?this.am.map((x,i)=>x+(am[i]-x)*.1):am;
   for(let i=0;i<2;i++){const md=side(i,R[i*3+2],T0)+(T0*(R[i*3]*this.gim[0]+R[i*3+1]*this.gim[1])+R[i*3]*this.fin[0]+R[i*3+1]*this.fin[1])/m;this.push[i]+=(am[i]-md-this.push[i])*.02/K.tau;}}
  // Engine check: compare the push felt along the body with the push ordered, and order more if the engine is weak.
  if(this.acc&&this.thr>.3&&this.on){const felt=(this.acc[2]*m-ax*up[2])/(this.thr*CAR.Tmax);this.eff+=(clamp(felt,.6,1.2)-this.eff)*.02/1.0;}
  if(!this.on&&!this.cut){this.phase="Coast";const tl=Math.max((h-2800)/Math.max(-vz,1),0)+20,c=[0,1].map(i=>-3*(s.p[i]+s.v[i]*tl*.75)/(tl*tl)*2);aim=lean(c,0,K.l0*D2R);
   const he=h+vz*.45,need=(vz*vz-vf*vf)/(2*Math.max(he-3,1));if(vz<-5&&need>=K.dec){ // light the engine when a steady braking of K.dec would just stop it
    this.on=true;this.lit=this.t;}}
  if(this.on){this.phase=h>60?"Landing burn":"Touchdown";
   const tgo=clamp(2*Math.max(h,.05)/Math.max(-vz-vf,.5),.35,60),c=[0,0,0];
   // sideways: close the gap in proportion to the time left, so position fades as (time left)^n and speed fades with it
   const k=K.n/Math.max(tgo-K.early,K.tmin),cap=K.brake*Math.max(tgo-.8,0);for(let i=0;i<2;i++){const v=s.v[i]+(this.am?this.am[i]:0)*K.lead,want=clamp(-k*s.p[i],-cap,cap);c[i]=(want-v)*K.kv;}
   const zem=-(h+vz*tgo-.5*G*tgo*tgo),zev=vf-(vz-G*tgo);c[2]=6*zem/(tgo*tgo)-2*zev/tgo;
   if(h<12)c[2]=G+clamp(1.6*(-Math.sqrt(vf*vf+2*5.5*Math.max(h,0))-vz)+5.5,-4,16);
   const drag=.5*rho(h)*vz*vz*CAR.Ca*Math.PI/4*CAR.dia*CAR.dia/m;
   thr=clamp(m*(c[2]-drag)/(CAR.Tmax*this.eff*Math.max(up[2],.8)),CAR.minThr,1);aim=lean(c,thr*CAR.Tmax,(h>300?K.l1:h>K.h2?K.l2:4)*D2R);
   if(vz>.3&&h<40&&this.t-this.lit>3){this.on=false;this.cut=true;thr=0;}
  }
  if(this.cut){this.phase="Engine off";aim=[0,0,1];}
  // attitude: turn the long axis toward aim, damp rates, hold roll
  const b=rotT(R,aim),e=V.cross([0,0,1],b);for(let i=0;i<2;i++)this.lag[i]=clamp(this.lag[i]+e[i]*.02*K.ki,-.05,.05);const I=m*CAR.len*CAR.len/14,kw=K.kw,tq=[I*(kw*kw*(e[0]+this.lag[0])-1.9*kw*s.w[0]),I*(kw*kw*(e[1]+this.lag[1])-1.9*kw*s.w[1])],T=this.thr*CAR.Tmax,qb=.5*rho(h)*V.dot(s.v,s.v),fmax=qb*CAR.finArea*CAR.finCL;
  let left=tq,gim=[0,0];if(T>1e5){const g=[-tq[1]/(T*CAR.cg),tq[0]/(T*CAR.cg)];gim=g.map(x=>clamp(x,-CAR.gimbal,CAR.gimbal));left=[tq[0]-gim[1]*T*CAR.cg,tq[1]+gim[0]*T*CAR.cg];}
  const fin=[clamp(left[1]/CAR.finUp,-fmax,fmax),clamp(-left[0]/CAR.finUp,-fmax,fmax)];
  this.cmd={thr:this.on&&this.fuel>0?thr:0,gim,fin,aim,roll:clamp(-4e5*s.w[2],-CAR.rcs,CAR.rcs)};}
 sense(){const s=SENS,r=this.r,dt=this.dt,sd=Math.sqrt(dt);
  for(let i=0;i<3;i++){this.ba[i]+=s.aw*sd*r.n();this.bg[i]+=s.gw*sd*r.n();this.gd[i]+=-this.gd[i]*dt/s.gdTau+s.gd*Math.sqrt(2/s.gdTau)*sd*r.n();}
  this.acc=V.add(V.add(this.spec,this.ba),r.n3(s.an/sd));this.gyro=V.add(V.add(this.w,this.bg),r.n3(s.gn/sd));}
 estimate(){const s=SENS,r=this.r,dt=this.dt,f=this.kf;f.predict(this.acc,this.gyro,dt);this.raw.q=Q.unit(Q.mul(this.raw.q,Q.rotvec(V.mul(this.gyro,dt))));
  if(this.n%Math.round(1/(s.gpsHz*dt))===0&&!this.fault("gps")){const z=this.p.map((x,i)=>x+this.gd[i]+s.gp[i]*r.n()),vz=V.add(this.v,r.n3(s.gv));f.gps(z,vz,s.gp,s.gv);this.raw.p=z;this.raw.v=vz;}
  else this.raw.p=V.add(this.raw.p,V.mul(this.raw.v,dt));
  const h=this.base();if(this.n%Math.round(1/(s.radarHz*dt))===0&&h<s.radarMax&&!this.fault("radar")){const sg=s.radarN+s.radarFrac*h,z=h+sg*r.n();f.radar(z,sg);this.raw.radar=z;this.raw.radarT=this.t;}
  if(this.n%20===0){this.neesSum+=f.nees(this.p,this.v);this.neesN++;}}
 forces(p,v,q,w,m){const R=Q.mat(q),wv=this.windAt(p[2]),u=rotT(R,V.sub(v,wv)),A=Math.PI/4*CAR.dia*CAR.dia,d=.5*rho(p[2]),sp=V.len(u),sd=Math.hypot(u[0],u[1]),T=this.thr*CAR.Tmax*this.thrustScale*(this.fault("thrust")?.85:1);
  const F=[T*Math.sin(this.gim[0]),T*Math.sin(this.gim[1]),T*Math.cos(this.gim[0])*Math.cos(this.gim[1])],M=[CAR.cg*F[1],-CAR.cg*F[0],this.cmd.roll||0];
  const kn=this.dragScale*(d*sp*A*CAR.CNa+d*sd*CAR.dia*CAR.len*CAR.cross),n=[-kn*u[0],-kn*u[1]];F[0]+=n[0]+this.fin[0];F[1]+=n[1]+this.fin[1];F[2]-=this.dragScale*d*CAR.Ca*A*sp*u[2];
  M[0]+=-CAR.cpUp*n[1]-CAR.finUp*this.fin[1];M[1]+=CAR.cpUp*n[0]+CAR.finUp*this.fin[0];
  // spinning body pushes air aside: light pitch damping
  const pd=d*sp*CAR.dia*Math.pow(CAR.len,3)/40;M[0]-=pd*w[0];M[1]-=pd*w[1];
  const I=m*CAR.len*CAR.len/14,Iz=m*CAR.dia*CAR.dia/8,sf=V.mul(F,1/m),a=rot(R,sf);a[2]-=G;return{a,sf,al:[(M[0]-(Iz-I)*w[1]*w[2])/I,(M[1]-(I-Iz)*w[0]*w[2])/I,M[2]/Iz],qb:d*sp*sp};}
 step(){if(this.done)return;const dt=this.dt,r=this.r;
  for(let i=0;i<3;i++){const sg=this.o.gust*(i===2?.4:1),tau=3;this.g[i]+=-this.g[i]*dt/tau+sg*Math.sqrt(2*dt/tau)*r.n();}
  this.sense();this.estimate();if(this.n%2===0)this.guide();
  if(this.fuel<=0)this.on=false;const lag=(x,c,tau,rate)=>x+clamp((c-x)*dt/tau,-rate*dt,rate*dt);
  this.thr=this.fuel>0&&this.on?lag(this.thr,this.cmd.thr,CAR.thrTau,2.5):Math.max(0,this.thr-dt*4);
  if(!this.fault("gimbal"))for(let i=0;i<2;i++)this.gim[i]=lag(this.gim[i],this.cmd.gim[i],CAR.gimTau,CAR.gimbalRate);for(let i=0;i<2;i++)this.fin[i]+=(this.cmd.fin[i]-this.fin[i])*dt/.08;
  const m=this.mass(),A=this.forces(this.p,this.v,this.q,this.w,m); // midpoint rule
  const h=dt/2,p2=V.add(this.p,V.mul(this.v,h)),v2=V.add(this.v,V.mul(A.a,h)),w2=V.add(this.w,V.mul(A.al,h)),q2=Q.unit(Q.mul(this.q,Q.rotvec(V.mul(this.w,h)))),B=this.forces(p2,v2,q2,w2,m);
  this.p=V.add(this.p,V.mul(v2,dt));this.v=V.add(this.v,V.mul(B.a,dt));this.w=V.add(this.w,V.mul(B.al,dt));this.q=Q.unit(Q.mul(this.q,Q.rotvec(V.mul(w2,dt))));this.spec=B.sf;this.maxQ=Math.max(this.maxQ,B.qb);
  this.fuel-=this.thr*CAR.Tmax*this.thrustScale/(CAR.isp*G)*dt;this.t+=dt;this.n++;
  if(this.base()<=0||this.t>120)this.finish();}
 finish(){this.done=true;const R=Q.mat(this.q),foot=V.add(this.p,rot(R,[0,0,-CAR.cg])),vf=V.add(this.v,rot(R,V.cross(this.w,[0,0,-CAR.cg]))),tilt=Math.acos(clamp(R[8],-1,1)),x={down:-this.v[2],side:Math.hypot(vf[0],vf[1]),tilt,miss:Math.hypot(foot[0],foot[1]),x:foot[0],y:foot[1],fuel:Math.max(this.fuel,0),t:this.t,nees:this.neesSum/this.neesN,rejected:this.kf.rej},why=[];
  if(x.down>LIMIT.down)why.push("too fast");if(x.side>LIMIT.side)why.push("sliding");if(tilt>LIMIT.tilt)why.push("tilted");if(x.miss>LIMIT.pad)why.push("missed the pad");if(this.t>120)why.push("timed out");x.ok=!why.length;x.why=why;this.phase=x.ok?"Landed":"Lost";this.on=false;this.thr=0;this.result=x;}
 run(){while(!this.done)this.step();return this.result;}
}
return{K,V,Q,rot,rotT,rng,CAR,LIMIT,SENS,Filter,Flight,G,D2R,rho};
});
