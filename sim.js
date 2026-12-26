/* Booster descent from 60 km to a moving ship: rigid-body physics, air, grid fins, legs that can crush, noisy sensors, an 18-state
   Kalman filter, guidance and control. No libraries. The web page and the test flights use exactly this code.
   Units: m, s, kg, N, rad. World z is up, x is downrange, and zero is the middle of a level deck. */
(function(root,make){ if(typeof module==="object"&&module.exports) module.exports=make(require("./planner.js")); else root.Rocket=make(root.Planner); })(typeof self!=="undefined"?self:this,function(Planner){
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
/* ---------- air: US Standard Atmosphere 1976, lower layers ---------- */
const LAY=[[0,288.15,-.0065,101325],[11000,216.65,0,22632.1],[20000,216.65,.001,5474.89],[32000,228.65,.0028,868.019],[47000,270.65,0,110.906],[51000,270.65,-.0028,66.9389],[71000,214.65,-.002,3.95642]],Re=6371e3;
function air(h){ const z=Re*Math.max(h,0)/(Re+Math.max(h,0)); let i=LAY.length-1; while(i&&z<LAY[i][0])i--; const[b,T0,L,p0]=LAY[i],T=Math.max(T0+L*(z-b),180),p=L?p0*Math.pow(T/T0,-.0341632/L):p0*Math.exp(-.0341632*(z-b)/T0); return{rho:p/(287.053*T),p,a:Math.sqrt(401.874*T),T}; }
const grav=h=>G*Math.pow(Re/(Re+h),2);
/* ---------- vehicle: a Falcon-size booster from public estimates ---------- */
const CAR={dry:25600,fuel:11800,len:47,dia:3.66,cg:15.5,foot:17.5,top:27,engines:3,Tsl:845e3,Tvac:914e3,ispSL:282,ispVac:311,minThr:.4,gimbal:5*D2R,gimbalRate:20*D2R,thrTau:.18,gimTau:.05,
 cpUp:6,finUp:26.5,finArm:2.9,finArea:3.1,finCL:2.4,finMax:20*D2R,finTau:.07,rcs:3.2e3,rcsArm:26,legR:8.6,legK:1.1e6,legC:9e4,crush:3.6e5,stroke:.75,mu:.5};
const S0=Math.PI/4*CAR.dia*CAR.dia, PLAN=CAR.dia*CAR.len*.8; // frontal area; side area times crossflow drag
/* Drag of an engines-first booster with grid fins out, times area over mass, against Mach number. Fitted to two real flights (data/fit.js). */
const CDM=[[0,.82],[.95,.82],[1.2,1.60],[1.7,1.82],[2.3,2.03],[3,1.82],[4,1.95],[9,1.95]], AX=.7; // AX: share of the drag that acts along the body, the rest (fins, legs) along the wind
function cd(M){ let i=0; while(i<CDM.length-2&&M>CDM[i+1][0])i++; const[a,x]=CDM[i],[b,y]=CDM[i+1]; return x+(y-x)*clamp((M-a)/(b-a),0,1); }
/* side force per unit pressure for a lean angle a */
const sideArea=a=>S0*3*Math.sin(a)*Math.cos(a)+PLAN*Math.sin(a)*Math.abs(Math.sin(a));
const finGrip=M=>M>.85&&M<1.2?.65:1; // lattice fins choke near the speed of sound
const mach=(v,h)=>v/air(h).a;
const thrustMax=h=>CAR.Tvac-(CAR.Tvac-CAR.Tsl)*air(h).p/101325, isp=h=>CAR.ispVac-(CAR.ispVac-CAR.ispSL)*air(h).p/101325;
const SHIP={w:52,l:91,deck:5.5};
/* ---------- Kalman filter: position, velocity, attitude error, accelerometer bias, gyro bias, GPS drift ---------- */
const N=18;
class Filter{
 constructor(p,v,q,s){this.p=p.slice();this.v=v.slice();this.q=q.slice();this.ba=[0,0,0];this.bg=[0,0,0];this.gd=[0,0,0];this.s=s;this.P=new Float64Array(N*N);this.rej=0;
  const d=[s.p0,s.p0,s.p0,s.v0,s.v0,s.v0,s.th0,s.th0,s.th0,s.ba0,s.ba0,s.ba0,s.bg0,s.bg0,s.bg0,s.gd,s.gd,s.gd];d.forEach((x,i)=>this.P[i*N+i]=x*x);this.A=new Float64Array(N*N);this.B=new Float64Array(N*N);}
 predict(f,w,dt){const s=this.s,a=V.sub(f,this.ba),o=V.sub(w,this.bg),R=Q.mat(this.q),acc=rot(R,a);acc[2]-=grav(this.p[2]);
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
 radar(z,r){const R=Q.mat(this.q),c=-CAR.foot;/* foot height = p + R*(0,0,-foot); its slope with attitude error is -R[e]x */
  this.update([[2,1],[6,-R[7]*c],[7,R[6]*c]].map(([i,x])=>[i,x]),z-(this.p[2]+R[8]*c),r*r,6);}
 /* squared error in units of the filter's own uncertainty, first n states; should average n */
 nees(p,v){const e=[...V.sub(p,this.p),...V.sub(v,this.v)],n=6,M=[];for(let i=0;i<n;i++){M.push([]);for(let j=0;j<n;j++)M[i].push(this.P[i*N+j]);M[i].push(e[i]);}
  for(let i=0;i<n;i++){let b=i;for(let k=i+1;k<n;k++)if(Math.abs(M[k][i])>Math.abs(M[b][i]))b=k;[M[i],M[b]]=[M[b],M[i]];for(let k=0;k<n;k++)if(k!==i){const f=M[k][i]/M[i][i];for(let j=i;j<=n;j++)M[k][j]-=f*M[i][j];}}
  let s=0;for(let i=0;i<n;i++)s+=e[i]*M[i][n]/M[i][i];return s;}
}
const SENS={an:.03,gn:.0004,aw:.0006,gw:1e-5,ba0:.05,bg0:.0006,p0:12,v0:.6,th0:.004,gd:1.2,gdTau:80,gpsHz:10,gp:[.7,.7,1.2],gv:.1,radarHz:25,radarMax:2500,radarN:.08,radarFrac:.004};
/* settings that guidance may use; frozen before the final flights */
const K={pT:1,pGate:3,pFast:7,pUp:0,low:0,t1:0,t3:.2,longer:.5,gate:8,vGate:8,aGate:4,upright:1.5,wreg:.012,beside:[0,-62],hEntry:51500,vEntry:900,entryThr:.68,maxLean:11*D2R,zem:3.2,f:.7,cap:.22,nodes:20,replan:.5,burnLean:16*D2R,smooth:5,hold:10,learn:.3,ka:2,kr:3.4,ahead:1.1,end:1,trust:.12,even:.1,head:.6,fastLean:4*D2R,vTouch:1.4,kp:.12,kd:.55};
const LEG=[45,135,225,315].map(d=>[Math.cos(d*D2R),Math.sin(d*D2R)]);
/* ---------- one flight ---------- */
class Flight{
 constructor(o={}){ this.o=Object.assign({seed:1,nav:"kalman",guide:"plan",wind:8,gust:1.2,sea:1.5,f:K.f,beside:K.beside,faults:{},disperse:1},o); const r=this.r=rng(this.o.seed*7919+13),k=this.o.disperse,s=SENS;
  this.t=0;this.dt=.01;this.n=0;this.events=[];this.phase="Coast";this.fuel=CAR.fuel*(1+k*.03*r.n());this.thrustScale=1+k*.012*r.n();this.dragScale=1+k*.05*r.n();this.rhoScale=1+k*.03*r.n();
  const a=r.u()*2*Math.PI,b=a+(r.u()-.5)*1.4;this.wd=[Math.cos(a),Math.sin(a)];this.jd=[Math.cos(b),Math.sin(b)];this.jet=(22+10*r.n())*(this.o.wind>0?1:0);
  this.wErr=[k*2.5*r.n(),k*2.5*r.n()];this.wErrJ=[k*3*r.n(),k*3*r.n()];if(!(this.o.wind>0))this.wErr=this.wErrJ=[0,0];this.g=[0,0,0];
  this.sea=[];for(let i=0;i<4;i++)this.sea.push({w:2*Math.PI/(6.5+i*1.9+r.u()),h:this.o.sea*.16*(.6+.8*r.u()),px:this.o.sea*.0032*(.5+r.u()),py:this.o.sea*.0042*(.5+r.u()),a:r.u()*6.283,b:r.u()*6.283,c:r.u()*6.283});
  this.v=[640+k*12*r.n(),k*8*r.n(),-(905+k*10*r.n())];this.p=[0,0,62000+k*250*r.n()];
  // start on a path that would come down near the ship, then miss by a kilometre or so
  const hit=this.predict(this.p,this.v,this.mass(),true,true);this.p[0]=-hit.x+this.o.beside[0]+k*900*r.n();this.p[1]=-hit.y+this.o.beside[1]+k*700*r.n();
  this.q=Q.fromTo([0,0,1],V.unit(V.mul(this.v,-1)));this.q=Q.unit(Q.mul(this.q,Q.rotvec(r.n3(.02*k))));this.w=r.n3(.002*k);
  this.thr=0;this.eng=0;this.gim=[0,0];this.fin=[0,0,0];this.legs=[0,0,0,0];this.legOut=0;this.on=false;this.lit=null;this.cut=false;this.done=false;this.result=null;this.touch=null;this.broke=null;this.spec=[0,0,0];this.maxQ=0;this.maxG=0;this.rcs=[0,0,0];
  this.cmd={thr:0,eng:0,gim:[0,0],fin:[0,0,0],aim:V.unit(V.mul(this.v,-1))};this.aim=this.cmd.aim;this.we=[0,0];this.sum=[0,0];this.plan=null;this.pred=null;this.deckZ=0;this.deckV=0;this.solves=0;this.peakThr=0;this.eff=1;
  this.ba=r.n3(s.ba0);this.bg=r.n3(s.bg0);this.gd=r.n3(s.gd);const p0=V.add(this.p,r.n3(s.p0)),v0=V.add(this.v,r.n3(s.v0)),q0=Q.unit(Q.mul(this.q,Q.rotvec(r.n3(s.th0))));
  this.kf=new Filter(p0,v0,q0,s);this.raw={p:p0.slice(),v:v0.slice(),q:q0.slice(),radar:null,radarT:-9};this.neesSum=0;this.neesN=0; }
 log(n){this.events.push([this.t,n,this.foot(),V.len(this.v)]);}
 mass(){return CAR.dry+Math.max(this.fuel,0);}
 foot(){return this.p[2]-CAR.foot*Q.mat(this.q)[8];} // height of the feet above the resting deck
 fault(n){const f=this.o.faults[n];return f!==undefined&&f!==null&&f!==false&&this.foot()<=f;} // each fault begins below a set height
 deck(t){let z=0,a=0,b=0,vz=0;for(const s of this.sea){z+=s.h*Math.sin(s.w*t+s.a);vz+=s.h*s.w*Math.cos(s.w*t+s.a);a+=s.px*Math.sin(s.w*t+s.b);b+=s.py*Math.sin(s.w*t+s.c);}return{z,vz,a,b};} // heave, and slope along x and y
 forecast(h){const lo=this.o.wind*Math.pow(clamp(h,2,1500)/10,.15)*Math.exp(-Math.pow(Math.max(h-1500,0)/9000,2)),j=this.jet*Math.exp(-Math.pow((h-11000)/4200,2));return[this.wd[0]*lo+this.jd[0]*j,this.wd[1]*lo+this.jd[1]*j];}
 /* the wind the computer believes in: the forecast plus what it has learned from being pushed off its plans */
 guess(h){const w=this.forecast(Math.max(h,3));return[w[0]+this.we[0],w[1]+this.we[1]];}
 /* sideways push of the wind on an upright, slow booster, beyond what the lean model already counts */
 breeze(ux,uy,sp,h,m){const l=Math.hypot(ux,uy),x=Math.max(0,l-.08*sp)*clamp((45-sp)/30,0,1),k=-.5*air(h).rho*PLAN*x*(1+CAR.cpUp/CAR.cg)/m;return[k*ux,k*uy];}
 /* pushed off the expected speed v0 over el seconds: work out what wind would do that */
 learn(s,h,m,v0,el){const Wq=this.guess(h),uq=V.sub(s.v,[Wq[0],Wq[1],0]),sq=Math.max(V.len(uq),5),fc=this.airSlope(sq,h,m,.08+K.t3*clamp((150-sq)/110,0,1),true)/sq+.5*air(h).rho*sq*cd(sq/air(h).a)*S0*.6/m+air(h).rho*PLAN*Math.max(0,Math.hypot(uq[0],uq[1])-.08*sq)*clamp((45-sq)/30,0,1)*1.39/m;for(let i=0;i<2;i++)this.we[i]=clamp(this.we[i]+K.learn*clamp((s.v[i]-v0[i])/el,-4,4)*fc/(fc*fc+K.wreg),-14,14);}
 windAt(h){const w=this.forecast(h),e=Math.min(1,h/1500),j=Math.exp(-Math.pow((h-11000)/4200,2)),f=h>22000?0:1,s=this.fault("gust")?14:0;return[w[0]+(this.wErr[0]*e+this.wErrJ[0]*j)*f+this.g[0]-this.wd[1]*s,w[1]+(this.wErr[1]*e+this.wErrJ[1]*j)*f+this.g[1]+this.wd[0]*s,this.g[2]];}
 nav(){ if(this.o.nav==="truth")return{p:this.p,v:this.v,q:this.q,w:this.w}; const w=V.sub(this.gyro||[0,0,0],this.o.nav==="kalman"?this.kf.bg:[0,0,0]);
  if(this.o.nav==="kalman")return{p:this.kf.p,v:this.kf.v,q:this.kf.q,w}; const r=this.raw,p=r.p.slice();if(r.radar!==null&&this.t-r.radarT<.2)p[2]=r.radar+CAR.foot*Q.mat(r.q)[8];return{p,v:r.v,q:r.q,w}; }
 /* fly the rest of the fall in the computer's head: entry burn if still to come, then drag and forecast wind, to the landing burn; then straight on to the deck */
 predict(p0,v0,m,burn,early){ let x=p0[0],y=p0[1],h=p0[2],vx=v0[0],vy=v0[1],vz=v0[2],t=0,b=burn; const path=[];
  for(let i=0;i<1200;i++){ const v=Math.hypot(vx,vy,vz); if(h<50||h<7000&&i%2===0&&this.late(h,v,-vz/v,m))break; const dt=h>9000?.5:.2,A=air(h),W=this.forecast(h),ux=vx-W[0],uy=vy-W[1],u=Math.hypot(ux,uy,vz),on=b&&h<K.hEntry&&v>K.vEntry; if(b&&h<K.hEntry&&v<=K.vEntry)b=false;
   const D=.5*A.rho*u*cd(u/A.a)*S0/m*(on?.3:1),T=on?3*K.entryThr*thrustMax(h)/m/v:0; if(on)m-=3*K.entryThr*thrustMax(h)/(isp(h)*G)*dt;
   const ax=-D*ux-T*vx,ay=-D*uy-T*vy,az=-D*vz-T*vz-grav(h); x+=vx*dt+.5*ax*dt*dt;y+=vy*dt+.5*ay*dt*dt;h+=vz*dt+.5*az*dt*dt;vx+=ax*dt;vy+=ay*dt;vz+=az*dt;t+=dt; if(i%4===0)path.push([x,y,h]); }
  const at={t,h,v:Math.hypot(vx,vy,vz)}; let hold=.45; // now the landing burn, pushing straight back along the path
  for(let i=0;i<500&&h>0;i++){ const dt=.15,A=air(h),W=this.forecast(Math.max(h,3)),v=Math.hypot(vx,vy,vz),ux=vx-W[0],uy=vy-W[1],u=Math.hypot(ux,uy,vz); if(vz>-3)break; const T=hold>0?0:this.o.f*thrustMax(h)/m/v,D=.5*A.rho*u*cd(u/A.a)*S0/m*(T?.6:1); hold-=dt;
   if(T)m-=this.o.f*thrustMax(h)/(isp(h)*G)*dt; const ax=-D*ux-T*vx,ay=-D*uy-T*vy,az=-D*vz-T*vz-grav(h);x+=vx*dt+.5*ax*dt*dt;y+=vy*dt+.5*ay*dt*dt;h+=vz*dt+.5*az*dt*dt;vx+=ax*dt;vy+=ay*dt;vz+=az*dt;if(i%6===0)path.push([x,y,Math.max(h,0)]); }
  path.push([x,y,0]); return{x,y,t:at.t,h:at.h,v:at.v,path}; }
 /* light the engine now and hold the chosen throttle: at what height would it stop? */
 stopHeight(h,v,c,m){h-=v*c*.45;for(let i=0;i<400&&v>K.vTouch&&h>-50;i++){const A=air(h),T=this.o.f*thrustMax(Math.max(h,0)),a=T/m+.5*A.rho*v*v*cd(v/A.a)*S0*.6/m-G*c,d=.15;h-=v*c*d;v-=a*d;m-=T/(isp(Math.max(h,0))*G)*d;c+=(1-c)*.02;}return h;}
 /* time to light it: burning now stops at or below the deck, and waiting another half second would be worse, not better */
 late(h,v,c,m){const now=this.stopHeight(h,v,c,m);if(now>0)return false;const A=air(h),a=.5*A.rho*v*v*cd(v/A.a)*S0/m-G*c;return this.stopHeight(h-v*c*.5,v-a*.5,c,m)<now;}
 /* sideways acceleration (m/s2 per radian of lean) from the air during the landing burn: negative means it pushes against the lean */
 airSlope(v,h,m,lean,trim){const A=air(h);return .5*A.rho*v*v*((trim?1+CAR.cpUp/CAR.cg:1)*(S0*3+PLAN*lean)-.6*AX*cd(v/A.a)*S0)/m;} // trim: the nozzle must also tilt to hold the lean, and that adds side push
 makePlan(s,m,tf,first,ref){ const N=K.nodes,M=N+1,foot=CAR.foot,r0=[s.p[0],s.p[1],s.p[2]-foot],old=ref||this.plan,Tm=thrustMax(200)*this.eff,lo=[],hi=[],gain=[],off=[],gs=[],cs=[],axs=[],cap=Math.min(.97,this.o.f+K.cap+(first?0:.12));
  let mk=m;for(let k=0;k<M;k++){ const tk=tf*k/N,x=clamp(k/N,0,1); let v,h,sg,u0; if(old){const e=this.planAt(this.t+tk*(ref?1:Math.min(1,(old.t0+old.tf-this.t)/tf)),old);v=e.v;h=e.p[2];sg=e.s;u0=e.u;}else{v=V.add(V.mul(s.v,1-x),[0,0,-K.vTouch*x]);h=r0[2]*(1-x)*(1-x);sg=this.o.f*Tm/mk;}
   const A=air(h),W=this.guess(h),u=[v[0]-W[0],v[1]-W[1],v[2]],sp=V.len(u),d=.5*A.rho*sp*cd(sp/A.a)*S0*.6/mk,lean=[-u[0]/Math.max(sp,8),-u[1]/Math.max(sp,8)];
   sg=Math.max(sg,8); if(!u0)u0=[lean[0]*sg*(1-x),lean[1]*sg*(1-x)]; const sl=this.airSlope(sp,h,mk,K.t1?clamp(Math.hypot(u0[0]/sg-lean[0],u0[1]/sg-lean[1]),.04,.5):.08+K.t3*clamp((150-sp)/110,0,1),true);  gain.push(1-sl/sg); gs.push([sl*u0[0]/(sg*sg),sl*u0[1]/(sg*sg)]); /* the air feels the lean, u/s, so a harder push at the same lean must not count as more side force */ const br=this.breeze(u[0],u[1],sp,h,mk); off.push([sl*(lean[0]-u0[0]/sg)-d*u[0]+br[0],sl*(lean[1]-u0[1]/sg)-d*u[1]+br[1],-d*u[2]-grav(h)]);
   {const a=(CAR.minThr+K.low)*Tm/mk,b=cap*Tm/mk,w=old?this.wide?.3:K.trust:.35,c=clamp(sg,a,b);lo.push(Math.max(a,c*(1-w)));hi.push(Math.max(Math.min(b,c*(1+w)),a*1.03));}const left=tf-tk,strong=clamp((.55-gain[k])/.5,0,1);axs.push(V.unit([strong*lean[0],strong*lean[1],1]));cs.push(Math.cos(left<K.upright?1.5*D2R:Math.min(K.burnLean*(1-strong)+(this.wide?1.6:1)*K.fastLean*strong,(1.5+(left-K.upright)*3)*D2R)));mk-=sg*mk/(G*isp(h))*tf/N; }
  const z=Planner.solve({N,tf,r0,v0:s.v,rT:[0,0,K.gate],vT:[0,0,-K.vGate],gain,gs,off,lo,hi,cos:cs,ax:axs,now:this.lean?[this.lean[0]*this.push0,this.lean[1]*this.push0]:null,hold:K.hold,smooth:K.smooth,even:K.even}); this.solves++; if(!z)return null;
  // roll the answer forward so the page can draw it and the steering can follow it
  const P=[r0.slice()],Vv=[s.v.slice()];for(let k=0;k<N;k++){const a=j=>[0,1,2].map(i=>(i<2?z.u[j][i]*gain[j]+z.s[j]*gs[j][i]:z.u[j][2])+off[j][i]),A=a(k),B=a(k+1),p=P[k],v=Vv[k],d=z.dt;P.push(p.map((x,i)=>x+v[i]*d+d*d*(A[i]/3+B[i]/6)));Vv.push(v.map((x,i)=>x+d*(A[i]+B[i])/2));}
  return Object.assign(z,{t0:this.t,P,V:Vv,gain,cost:z.fuel+K.even*z.even+20*z.missR+30*z.missV+z.s.reduce((q,x,k)=>q+K.head*Math.max(0,x-this.o.f*Tm/m)**2*z.dt,0)}); }
 planAt(t,z=this.plan){const x=clamp((t-z.t0)/z.dt,0,K.nodes-1e-6),k=Math.floor(x),f=x-k,m=(a,b)=>a.map((q,i)=>q+(b[i]-q)*f);return{p:m(z.P[k],z.P[k+1]),v:m(z.V[k],z.V[k+1]),u:m(z.u[k],z.u[k+1]),s:z.s[k]+(z.s[k+1]-z.s[k])*f,g:z.gain[k]+(z.gain[k+1]-z.gain[k])*f};}
 guide(){ const s=this.nav(),R=Q.mat(s.q),up=[R[2],R[5],R[8]],m=this.mass(),h=s.p[2]-CAR.foot*R[8],spd=V.len(s.v),back=V.unit(V.mul(s.v,-1)); let aim=back,thr=0,eng=0,rate=6*D2R;
  if(this.phase==="Coast"&&h<K.hEntry){this.phase="Entry burn";this.on=true;this.log("Entry burn");}
  if(this.phase==="Entry burn"&&spd<K.vEntry){this.phase="Steering on fins";this.on=false;this.log("Entry burn ends");}
  const falling=!this.lit&&!this.cut;
  if(falling&&this.n%50===0)this.pred=this.predict(s.p,s.v,m,this.phase!=="Steering on fins");
  if(falling&&this.pred){ const e=[this.pred.x-this.o.beside[0],this.pred.y-this.o.beside[1],0],tg=this.pred.t+6,c=V.mul(e,-K.zem/(tg*tg)),along=V.dot(c,back),lat=V.sub(c,V.mul(back,along)),L=V.len(lat);
   if(this.phase==="Entry burn"){const T=3*K.entryThr*thrustMax(h)/m;aim=V.unit(V.add(back,V.mul(lat,Math.min(1/T,.21/Math.max(L,1e-6)))));thr=K.entryThr;eng=3;}
   else if(this.phase==="Steering on fins"){ const A=air(h),W=this.forecast(h),u=[s.v[0]-W[0],s.v[1]-W[1],s.v[2]],sp=V.len(u),q=.5*A.rho*sp*sp,ub=V.unit(V.mul(u,-1)); let al=0; // smallest lean whose side push is enough
     for(;al<K.maxLean;al+=.004)if(q*(.77*sideArea(al)-AX*cd(sp/A.a)*S0*Math.sin(al))/m>=L)break; if(h>32000)al=0; aim=V.unit(V.add(ub,V.mul(lat,-Math.tan(al)/Math.max(L,1e-6)))); rate=5*D2R; }
   else rate=1.2*D2R;
   // light the landing engine when steady braking at the chosen throttle would just reach zero at the deck
   if(this.phase==="Steering on fins"&&(this.hand?this.hand.thr>0:h<9000&&this.n%10===0&&this.late(h,spd,-s.v[2]/spd,m))){this.phase="Landing burn";this.on=true;this.lit=this.t;this.log("Landing burn");} }
  if(this.lit!==null&&!this.cut){ eng=1; const since=this.t-this.lit,Tm=thrustMax(Math.max(h,0))*this.eff; thr=this.o.f;
   const running=this.thr>.2; if(!running&&since<.6)aim=back; else if(!running)aim=back; else {
    if(!this.confirmed){this.confirmed=true;this.log("Engine confirmed, aim moves to the deck");}
    // engine check: compare the push felt along the body with the push ordered
    if(this.acc){const W=this.guess(h),u=[s.v[0]-W[0],s.v[1]-W[1],s.v[2]],sp=V.len(u),d=.5*air(h).rho*sp*cd(sp/air(h).a)*S0*.6/m;
     const felt=(this.acc[2]+d*AX*(R[2]*u[0]+R[5]*u[1]+R[8]*u[2]))*m/(this.thr*thrustMax(h));if(since>1.2&&this.thr>.3)this.eff+=(clamp(felt,.6,1.15)-this.eff)*.02/1;}
    this.lean=[up[0],up[1]];this.push0=Math.max(this.thr,.4)*Tm/m;
    const left=this.plan?this.plan.t0+this.plan.tf-this.t:99;
    if(this.o.guide==="plan"&&!this.hand){
     if(!this.plan){const T0=2*h/Math.max(-s.v[2],5);let best=null;for(const f of[.9,.97,1.04,1.11,1.18]){const z=this.makePlan(s,m,T0*f,true);if(z&&(!best||z.cost<best.cost))best=z;}for(let i=0;i<3&&best;i++)best=this.makePlan(s,m,best.tf,true,best)||best;this.plan=best;this.nextPlan=this.t+K.replan;}
     else if(this.t>=this.nextPlan&&left>1.3&&h>K.gate+4){
      // whatever pushed it off the last plan (wind, model error) is assumed to keep pushing
      const c0=this.planAt(this.t),el=Math.max(this.t-this.plan.t0,.2);this.learn(s,h,m,c0.v,el);let best=null;for(const d of[-.5,0,K.longer]){if(left+d<1.2)continue;const z=this.makePlan(s,m,left+d,false);if(z&&(!best||z.cost<best.cost))best=z;}if(best)best=this.makePlan(s,m,best.tf,false,best)||best;const bad=z=>z?z.missR+2*z.missV:1e9;
      if(bad(best)>2){this.wide=true;const z=this.makePlan(s,m,best?best.tf:left,false);if(bad(z)<bad(best))best=z;this.wide=false;} // allow bigger changes when the careful step cannot reach the deck
      const c=this.planAt(this.t),off=V.len(V.add(V.sub([s.p[0],s.p[1],s.p[2]-CAR.foot],c.p),V.mul(V.sub(s.v,c.v),left)))+bad(this.plan);if(bad(best)<off+2)this.plan=best;this.nextPlan=this.t+(left>6?K.replan:.3);}
     if(this.plan){const e=this.planAt(this.t+K.ahead),c=this.planAt(this.t),dp=V.sub(c.p,[s.p[0],s.p[1],s.p[2]-CAR.foot]),dv=V.sub(c.v,s.v),fb=[0,1,2].map(i=>K.kp*dp[i]+K.kd*dv[i]),g=e.g/(e.g*e.g+.2),u=[e.u[0]+clamp(fb[0]*g,-2.5,2.5),e.u[1]+clamp(fb[1]*g,-2.5,2.5),e.u[2]+clamp(fb[2],-5,5)];aim=V.unit(u);const lm=clamp((K.end+left*3)*D2R,0,K.burnLean+6*D2R),nx=Math.hypot(aim[0],aim[1]);if(nx>Math.sin(lm)){const c=Math.sin(lm)/nx;aim=V.unit([aim[0]*c,aim[1]*c,Math.cos(lm)]);}thr=V.dot(u,up)*m/Tm;} }
    else { // the older way: a polynomial in time for each axis (used on Apollo), no limits considered
     const tg=clamp(K.pT*2*Math.max(h-K.pGate,0)/Math.max(-s.v[2]+K.vGate,.5),1.2,60),W=this.guess(h),sp=spd,sl=this.airSlope(sp,h,m,.08,true),sg=Math.max(this.thr*Tm/m,8),gn=1-sl/sg,d=.5*air(h).rho*sp*sp*cd(sp/air(h).a)*S0*.6/m,ub=[s.v[0]-W[0],s.v[1]-W[1]];
     // same wind learning as the planner: add up the push it expects from its lean, then compare
     if(!this.ex||this.t-this.ex.t>=.5){if(this.ex)this.learn(s,h,m,this.ex.v,this.t-this.ex.t);this.ex={t:this.t,v:s.v.slice()};}
     for(let i=0;i<2;i++)this.ex.v[i]+=.02*(this.thr*Tm/m*up[i]-sl*(up[i]+ub[i]/Math.max(sp,8))-d*ub[i]/Math.max(sp,1));
     const c=[0,1,2].map(i=>{const vT=i===2?-K.vGate:0,pp=i===2?h-K.pGate:s.p[i];return -6*(pp+s.v[i]*tg)/(tg*tg)-2*(vT-s.v[i])/tg;});
     const u=[0,1].map(i=>(c[i]+(sl/Math.max(sp,8)+d/Math.max(sp,1))*(s.v[i]-W[i]))*gn/(gn*gn+.2));u.push(c[2]+G-d);const lim=Math.tan(Math.min(gn<.4?K.pFast*D2R+Math.hypot(s.v[0],s.v[1])/spd:K.burnLean,(1.5+Math.max(tg-(this.hand?this.hand.up:K.pUp),0)*3)*D2R))*Math.max(u[2],1),l=Math.hypot(u[0],u[1]);if(l>lim){u[0]*=lim/l;u[1]*=lim/l;}aim=V.unit(u);thr=V.len(u)*m/Tm;
     if(this.hand){const c=this.hand;aim=V.unit([aim[0]+c.x,aim[1]+c.y,aim[2]]);thr=Math.max(c.thr,CAR.minThr);if(s.v[2]>1.5){this.cut=true;this.on=false;this.log("Engine off");}} } // a person runs the engine and may nudge the lean; once lit it can't go below 40%
    if(!this.hand&&(h<K.gate+.5||(this.plan&&left<.15)||this.final)){ this.final=true; // last seconds: match a braking curve against radar height above the moving deck
     const vr=s.v[2]-this.deckV,hr=Math.max(h-this.deckZ+vr*.2,0),want=-Math.sqrt(K.vTouch*K.vTouch+2*K.aGate*hr),c=3*(want-vr)+(hr>.2?K.aGate*Math.min(1,-vr/3):0)+G;thr=c*m/Tm/Math.max(up[2],.9);
     const tl=Math.max(hr/Math.max(-vr,.8),.6),Wn=this.guess(h),br=this.breeze(s.v[0]-Wn[0],s.v[1]-Wn[1],Math.max(-s.v[2],1),h,m),l=[0,1].map(i=>clamp((-1.1*s.v[i]-.12*s.p[i]*Math.min(1,tl/2)-br[i])/12,-.06,.06));aim=V.unit([l[0],l[1],1]); }
    if(this.touch!==null||(!this.hand&&this.final&&s.v[2]>.4)){this.cut=true;this.on=false;this.log("Engine off");} } }
  if(this.cut){aim=[0,0,1];thr=0;eng=0;this.phase=this.touch!==null?"On the deck":"Engine off";}
  // turn toward the aim: wanted turn rate from the angle error, then torque from nozzle, fins and gas jets in that order
  const b=rotT(R,aim),e=V.cross([0,0,1],b),I=m*CAR.len*CAR.len/13,Iz=m*2.6,A=air(h),q=.5*A.rho*this.rhoScale*spd*spd,M=spd/A.a,T=this.thr*this.eng*thrustMax(Math.max(h,0)),strong=T>1e5||q>4e3,kw=T>1e5?K.ka:q>4e3?1.1:.35,lim=T>1e5?9*D2R:rate;
  const amax=((T>1e5?T*CAR.gimbal*CAR.cg*.55:0)+Math.min(q,3e4)*2*CAR.finArea*CAR.finCL*.12*CAR.finUp+CAR.rcs*CAR.rcsArm*.7)/I,turn=x=>Math.sign(x)*Math.min(kw*Math.abs(x),lim,Math.sqrt(2*amax*Math.abs(x)));
  const wc=[turn(e[0]),turn(e[1]),0],tq=[I*(strong?K.kr:.9)*(wc[0]-s.w[0]),I*(strong?K.kr:.9)*(wc[1]-s.w[1]),Iz*1.2*(-s.w[2])];
  // the air twists the body too: work that out from the model and cancel it, then let a slow integral remove what is left
  {const W=this.guess(h),ub=rotT(R,[s.v[0]-W[0],s.v[1]-W[1],s.v[2]]),sd=Math.hypot(ub[0],ub[1]),N=q*sideArea(Math.atan2(sd,Math.abs(ub[2])+1e-9)),nx=sd>1e-6?-N*ub[0]/sd:0,ny=sd>1e-6?-N*ub[1]/sd:0;
   for(let i=0;i<2;i++)this.sum[i]=strong?clamp(this.sum[i]+e[i]*.02*.5,-.04,.04):0; tq[0]+=CAR.cpUp*ny+I*K.kr*this.sum[0];tq[1]+=-CAR.cpUp*nx+I*K.kr*this.sum[1];}
  let left=[tq[0],tq[1]],gim=[0,0];if(T>1e5){gim=[-tq[1]/(T*CAR.cg),tq[0]/(T*CAR.cg)].map(x=>clamp(x,-CAR.gimbal,CAR.gimbal));left=[tq[0]-gim[1]*T*CAR.cg,tq[1]+gim[0]*T*CAR.cg];}
  const fk=Math.max(q*2*CAR.finArea*CAR.finCL*finGrip(M)*CAR.finUp,1),Wn=this.guess(h),u=rotT(R,[s.v[0]-Wn[0],s.v[1]-Wn[1],s.v[2]]),sp=Math.max(spd,20),ax=Math.atan2(u[0],sp),ay=Math.atan2(u[1],sp); // the fin's own angle to the air
  const fin=q>300?[clamp(left[1]/fk+ax,-CAR.finMax,CAR.finMax),clamp(-left[0]/fk+ay,-CAR.finMax,CAR.finMax),clamp(tq[2]/Math.max(q*4*CAR.finArea*CAR.finCL*finGrip(M)*CAR.finArm,1),-8*D2R,8*D2R)]:[0,0,0];
  const J=CAR.rcs*CAR.rcsArm,rc=this.cut&&this.touch!==null&&this.t-this.touch>4?[0,0,0]:[clamp(left[0],-J,J),clamp(left[1],-J,J),clamp(tq[2],-CAR.rcs*3.5,CAR.rcs*3.5)];
  this.cmd={thr:this.on&&this.fuel>0?clamp(thr,CAR.minThr,1):0,eng:eng||this.cmd.eng,gim,fin,aim,rcs:rc}; }
 sense(){const s=SENS,r=this.r,dt=this.dt,sd=Math.sqrt(dt); for(let i=0;i<3;i++){this.ba[i]+=s.aw*sd*r.n();this.bg[i]+=s.gw*sd*r.n();this.gd[i]+=-this.gd[i]*dt/s.gdTau+s.gd*Math.sqrt(2/s.gdTau)*sd*r.n();}
  this.acc=V.add(V.add(this.spec,this.ba),r.n3(s.an/sd));this.gyro=V.add(V.add(this.w,this.bg),r.n3(s.gn/sd)); }
 estimate(){const s=SENS,r=this.r,dt=this.dt,f=this.kf; f.predict(this.acc,this.gyro,dt);this.raw.q=Q.unit(Q.mul(this.raw.q,Q.rotvec(V.mul(this.gyro,dt))));
  if(this.n%Math.round(1/(s.gpsHz*dt))===0&&!this.fault("gps")){const z=this.p.map((x,i)=>x+this.gd[i]+s.gp[i]*r.n()),vz=V.add(this.v,r.n3(s.gv));f.gps(z,vz,s.gp,s.gv);this.raw.p=z;this.raw.v=vz;} else this.raw.p=V.add(this.raw.p,V.mul(this.raw.v,dt));
  const h=this.foot();if(this.n%Math.round(1/(s.radarHz*dt))===0&&h<s.radarMax&&this.touch===null&&!this.fault("radar")){ const over=Math.abs(this.p[0])<SHIP.l/2&&Math.abs(this.p[1])<SHIP.w/2,d=this.deck(this.t),z=h-(over?d.z:-SHIP.deck)+(s.radarN+s.radarFrac*h)*r.n(),c=over?z:z-SHIP.deck; // it knows from its position whether deck or sea is below
   f.radar(c,Math.hypot(s.radarN+s.radarFrac*h,.12+.2*this.o.sea));this.raw.radar=c;this.raw.radarT=this.t;
   const n=this.nav(),e=(n.p[2]-CAR.foot*Q.mat(n.q)[8]-c);if(h<60&&over){const pr=this.deckZ+this.deckV/s.radarHz,k=.35;this.deckZ=pr+k*(e-pr);this.deckV=clamp(this.deckV+.06*s.radarHz*(e-pr),-1.5,1.5);} }
  if(this.n%20===0&&this.touch===null){this.neesSum+=f.nees(this.p,this.v);this.neesN++;} }
 forces(p,v,q,w,m){ const R=Q.mat(q),A=air(p[2]),W=this.windAt(p[2]),u=rotT(R,V.sub(v,W)),d=.5*A.rho*this.rhoScale,sp=V.len(u),sd=Math.hypot(u[0],u[1]),M=sp/A.a,T1=thrustMax(Math.max(p[2],0))*this.thrustScale*(this.fault("weak")?.8:1)*this.thr,n=this.eng,out=n===3&&this.fault("engineOut"),T=T1*(out?2:n);
  const F=[T*Math.sin(this.gim[0]),T*Math.sin(this.gim[1]),T*Math.cos(this.gim[0])*Math.cos(this.gim[1])],Mo=[CAR.cg*F[1]+this.rcs[0],-CAR.cg*F[0]+this.rcs[1],this.rcs[2]]; if(out)Mo[1]+=T1*1.2;
  const lean=Math.atan2(sd,Math.abs(u[2])+1e-9),q2=d*sp*sp,side=this.dragScale*q2*sideArea(lean),sh=T>1e5?(n===3?.3:.6):1,D=this.dragScale*q2*cd(M)*S0*sh,un=sd>1e-6?[u[0]/sd,u[1]/sd]:[0,0],nx=-side*un[0],ny=-side*un[1];
  F[0]+=nx-(1-AX)*D*u[0]/Math.max(sp,1e-6);F[1]+=ny-(1-AX)*D*u[1]/Math.max(sp,1e-6);F[2]+=-D*u[2]/Math.max(sp,1e-6);Mo[0]-=CAR.cpUp*ny;Mo[1]+=CAR.cpUp*nx;
  // grid fins: push depends on the fin's angle to the air it meets, including the body's own turning
  const V0=Math.max(sp,5),fa=q2*2*CAR.finArea*CAR.finCL*finGrip(M),cl=a=>clamp(a,-.42,.42),fx=fa*cl(this.fin[0]-Math.atan2(u[0]+w[1]*CAR.finUp,V0)),fy=fa*cl(this.fin[1]-Math.atan2(u[1]-w[0]*CAR.finUp,V0)); F[0]+=fx;F[1]+=fy;Mo[0]-=CAR.finUp*fy;Mo[1]+=CAR.finUp*fx;Mo[2]+=q2*4*CAR.finArea*CAR.finCL*finGrip(M)*CAR.finArm*(this.fin[2]-Math.atan2(w[2]*CAR.finArm,V0));
  const pd=d*sp*CAR.dia*Math.pow(CAR.len,3)/60;Mo[0]-=pd*w[0];Mo[1]-=pd*w[1];
  // legs: each foot is a stiff damped spring with a crushable core, sliding with friction on a moving, tilting deck
  this.load=0; if(p[2]<CAR.foot+14&&this.legOut>.5&&!this.broke){ const dk=this.deck(this.t); for(let i=0;i<4;i++){ const L=this.legs[i];if(L>=9)continue; const rb=[LEG[i][0]*CAR.legR,LEG[i][1]*CAR.legR,-(CAR.foot-L)],rw=rot(R,rb),x=p[0]+rw[0],y=p[1]+rw[1]; if(Math.abs(x)>SHIP.l/2||Math.abs(y)>SHIP.w/2)continue;
    const pen=dk.z+dk.a*x+dk.b*y-(p[2]+rw[2]);if(pen<=0)continue; const vf=V.add(v,rot(R,V.cross(w,rb)));let N=CAR.legK*pen-CAR.legC*(vf[2]-dk.vz);if(N<=0)continue; const lock=i===0&&this.o.faults.leg?1.5e4:CAR.crush;
    if(N>lock){this.crush=this.crush||[0,0,0,0];this.crush[i]=Math.max(this.crush[i],pen-lock/CAR.legK*.5);N=lock;} const vs=Math.hypot(vf[0],vf[1]),mu=CAR.mu*Math.min(1,vs/.15),f=rotT(R,[-N*mu*vf[0]/Math.max(vs,1e-6),-N*mu*vf[1]/Math.max(vs,1e-6),N]),tm=V.cross(rb,f); for(let j=0;j<3;j++){F[j]+=f[j];Mo[j]+=tm[j];}this.load+=N; } }
  const I=m*CAR.len*CAR.len/13,Iz=m*2.6,sf=V.mul(F,1/m),a=rot(R,sf);a[2]-=grav(p[2]);return{a,sf,al:[(Mo[0]-(Iz-I)*w[1]*w[2])/I,(Mo[1]-(I-Iz)*w[0]*w[2])/I,Mo[2]/Iz],q2}; }
 move(dt){const m=this.mass(),A=this.forces(this.p,this.v,this.q,this.w,m),h=dt/2,p2=V.add(this.p,V.mul(this.v,h)),v2=V.add(this.v,V.mul(A.a,h)),w2=V.add(this.w,V.mul(A.al,h)),q2=Q.unit(Q.mul(this.q,Q.rotvec(V.mul(this.w,h)))),B=this.forces(p2,v2,q2,w2,m); // midpoint rule
  this.p=V.add(this.p,V.mul(v2,dt));this.v=V.add(this.v,V.mul(B.a,dt));this.w=V.add(this.w,V.mul(B.al,dt));this.q=Q.unit(Q.mul(this.q,Q.rotvec(V.mul(w2,dt))));return B;}
 step(){ if(this.done)return;const dt=this.dt,r=this.r,sp=V.len(this.v);
  for(let i=0;i<3;i++){const sg=(this.o.wind>0?this.o.gust:0)*(i===2?.4:1)*(this.p[2]>22000?0:1),tau=clamp(300/Math.max(sp,40),.6,4);this.g[i]+=-this.g[i]*dt/tau+sg*Math.sqrt(2*dt/tau)*r.n();}
  this.seen=this.p;this.sense();this.estimate();if(this.n%2===0){this.guide();}
  if(this.fuel<=0)this.on=false;const lag=(x,c,tau,rate)=>x+clamp((c-x)*dt/tau,-rate*dt,rate*dt),dead=this.lit!==null&&this.o.faults.noLight,slow=this.fault("valve")?8:1;
  if(this.on&&!dead){this.eng=this.cmd.eng;this.thr=this.thr<.3?this.thr+dt*.9:lag(this.thr,this.cmd.thr,CAR.thrTau*slow,1.6/slow);}else{this.thr=Math.max(0,this.thr-dt*5);if(this.thr===0)this.eng=0;}
  for(let i=0;i<2;i++)this.gim[i]=lag(this.gim[i],this.cmd.gim[i],CAR.gimTau,CAR.gimbalRate); if(!this.fault("fins"))for(let i=0;i<3;i++)this.fin[i]+=(this.cmd.fin[i]-this.fin[i])*dt/CAR.finTau; else if(!this.stuck){this.stuck=true;this.fin[2]+=2.5*D2R;} this.rcs=this.cmd.rcs||[0,0,0];
  const h=this.foot();if(this.lit!==null&&this.legOut<1&&(h<420||this.legOut>0)){if(!this.legOut)this.log("Legs out");this.legOut=Math.min(1,this.legOut+dt/3.2);}
  let B;if(h<6){for(let i=0;i<10;i++)B=this.move(dt/10);}else B=this.move(dt);this.spec=B.sf;this.maxQ=Math.max(this.maxQ,B.q2);this.maxG=Math.max(this.maxG,V.len(B.sf)/G);this.q2=B.q2;
  if(this.crush)for(let i=0;i<4;i++){if(this.legs[i]<9&&this.crush[i]>this.legs[i]){this.legs[i]=this.crush[i];if(this.legs[i]>CAR.stroke){this.legs[i]=9;this.log("Leg "+(i+1)+" collapses");}}}
  this.peakThr=Math.max(this.peakThr,this.lit!==null?this.thr:0);this.fuel-=this.thr*this.eng*thrustMax(Math.max(this.p[2],0))*this.thrustScale/(isp(Math.max(this.p[2],0))*G)*dt;this.t+=dt;this.n++;
  if(this.load>0&&this.touch===null){this.touch=this.t;const R=Q.mat(this.q),d=this.deck(this.t),f=rot(R,[0,0,-CAR.foot]),vf=V.add(this.v,rot(R,V.cross(this.w,[0,0,-CAR.foot])));this.contact={down:-(this.v[2]-d.vz),side:Math.hypot(vf[0],vf[1]),tilt:Math.acos(clamp(R[8],-1,1)),x:this.p[0]+f[0],y:this.p[1]+f[1],fuel:this.fuel};this.log("Touchdown");}
  this.judge(); }
 judge(){ const R=Q.mat(this.q),nose=rot(R,[0,0,CAR.top]),tail=rot(R,[0,0,-CAR.cg]),d=this.deck(this.t),on=(x,y)=>Math.abs(x)<SHIP.l/2&&Math.abs(y)<SHIP.w/2,low=(a)=>{const x=this.p[0]+a[0],y=this.p[1]+a[1],z=this.p[2]+a[2];return on(x,y)?z<d.z+d.a*x+d.b*y:z<-SHIP.deck;};
  if(this.touch===null&&this.foot()<-CAR.foot*.2&&!on(this.p[0]+tail[0],this.p[1]+tail[1])&&low(tail))return this.finish(false,"fell in the sea");
  if(low(tail)&&this.touch!==null)return this.finish(false,"legs gave way");if(low(tail))return this.finish(false,"hit the deck too hard");if(low(nose))return this.finish(false,"tipped over");
  if(this.touch!==null&&this.t-this.touch>7){const still=V.len(this.w)<.03&&R[8]>Math.cos(11*D2R);if(still)return this.finish(true,"");if(this.t-this.touch>25)return this.finish(false,"never came to rest");}
  if(this.t>260)this.finish(false,"timed out"); }
 finish(ok,why){this.done=true;const c=this.contact||{};this.on=false;this.thr=0;this.phase=ok?"Landed":"Lost";this.broke=ok?null:why;this.result={ok,why,down:c.down,side:c.side,tilt:c.tilt,x:c.x!==undefined?c.x:this.p[0],y:c.y!==undefined?c.y:this.p[1],miss:Math.hypot(c.x!==undefined?c.x:this.p[0],c.y!==undefined?c.y:this.p[1]),fuel:Math.max(this.fuel,0),burn:this.lit!==null&&this.touch!==null?this.touch-this.lit:null,litH:(this.events.find(e=>e[1]==="Landing burn")||[])[2],maxG:this.maxG,maxQ:this.maxQ,peak:this.peakThr,t:this.t,nees:this.neesSum/Math.max(this.neesN,1),crushed:Math.max(...this.legs)};this.log(ok?"Landed":"Lost: "+why);}
 run(){while(!this.done)this.step();return this.result;}
}
return{K,V,Q,rot,rotT,rng,CAR,SENS,SHIP,LEG,Filter,Flight,G,D2R,air,grav,cd,sideArea,thrustMax,isp,clamp,S0,Planner};
});
