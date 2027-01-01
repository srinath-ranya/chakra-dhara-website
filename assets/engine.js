(function(){
"use strict";
var DEF={c:[[231,196,106],[108,196,189],[147,195,108]],ink:[244,239,227],dim:[120,160,128],line:[207,224,204]};
var GOLD,TEAL,LEAF,CREAM,DIM,LINE,COLS;
function setPal(p){p=p||DEF;GOLD=p.c[0];TEAL=p.c[1];LEAF=p.c[2];CREAM=p.ink;DIM=p.dim;LINE=p.line;COLS=[GOLD,TEAL,LEAF];}
setPal();
function rgba(c,a){a=a>0?(a<1?a:1):0;return "rgba("+(c[0]|0)+","+(c[1]|0)+","+(c[2]|0)+","+a.toFixed(3)+")";}
var PI=Math.PI;
function rng(seed){var s=seed>>>0||1;return function(){s^=s<<13;s>>>=0;s^=s>>>17;s^=s<<5;s>>>=0;return s/4294967296;};}
function gauss(r){return Math.sqrt(-2*Math.log(r()+1e-9))*Math.cos(2*PI*r());}
function fib(n,r,c){c=c||[0,0,0];var o=[],g=PI*(3-Math.sqrt(5));for(var i=0;i<n;i++){var y=1-2*(i+.5)/n,rr=Math.sqrt(1-y*y),a=g*i;o.push([c[0]+r*rr*Math.cos(a),c[1]+r*y,c[2]+r*rr*Math.sin(a)]);}return o;}
function seg(a,b,n){var o=[];for(var i=1;i<n;i++){var t=i/n;o.push([a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t]);}return o;}
function circle(c,r,n,plane){var o=[];for(var i=0;i<n;i++){var a=2*PI*i/n;o.push(plane==="xz"?[c[0]+r*Math.cos(a),c[1],c[2]+r*Math.sin(a)]:[c[0]+r*Math.cos(a),c[1]+r*Math.sin(a),c[2]]);}return o;}
function rect(x0,y0,x1,y1,step,z){z=z||0;var A=[x0,y0,z],B=[x1,y0,z],C=[x1,y1,z],D=[x0,y1,z],o=[];
  [[A,B],[B,C],[C,D],[D,A]].forEach(function(e){var L=Math.hypot(e[1][0]-e[0][0],e[1][1]-e[0][1]);o.push(e[0]);o=o.concat(seg(e[0],e[1],Math.max(2,Math.round(L/step))));});return o;}
function tag(arr,size,col){return arr.map(function(p){return [p[0],p[1],p[2],size,col];});}
function fit(arr,N,r){var out=[],L=arr.length,i;
  if(L>=N){for(i=0;i<N;i++)out.push(arr[Math.floor(i*L/N)]);}
  else{for(i=0;i<N;i++){var p=arr[i%L],j=i<L?0:0.014;out.push([p[0]+j*gauss(r),p[1]+j*gauss(r),p[2]+j*gauss(r),p[3],p[4]]);}}
  return out;}
function sortX(a){return a.slice().sort(function(p,q){return p[0]-q[0]||p[1]-q[1];});}

/* a small molecule: fused six and five rings with side groups, some out of plane */
function molecule(scale){
  scale=scale||1;var R=0.3*scale,at=[],bd=[],i;
  var c6=[-0.25*scale,0,0];
  for(i=0;i<6;i++){var a=(-90+60*i)*PI/180;at.push([c6[0]+R*Math.cos(a),c6[1]+R*Math.sin(a),0,1]);}
  for(i=0;i<6;i++)bd.push([i,(i+1)%6]);
  var v1=at[1],v2=at[2],ap=R/(2*Math.tan(36*PI/180)),Rp=R/(2*Math.sin(36*PI/180));
  var cp=[(v1[0]+v2[0])/2+ap,(v1[1]+v2[1])/2,0];
  [-72,0,72].forEach(function(d){var a=d*PI/180;at.push([cp[0]+Rp*Math.cos(a),cp[1]+Rp*Math.sin(a),0,1]);});
  bd.push([1,6],[6,7],[7,8],[8,2]);
  function out(k,deg,d,z,big){var p=at[k],a=deg*PI/180;at.push([p[0]+d*scale*Math.cos(a),p[1]+d*scale*Math.sin(a),(z||0)*scale,big]);bd.push([k,at.length-1]);return at.length-1;}
  out(0,-90,.27,0,.85); out(4,150,.27,.12,.85); var b=out(3,90,.27,0,.85); out(b,150,.22,-.18,.55);
  var r1=out(7,0,.27,0,.85); out(r1,-50,.22,.25,.55); out(r1,50,.22,-.25,.55); out(6,-72,.26,-.15,.6);
  return {at:at,bd:bd};
}
function moleculePts(scale,perBig,bondN){
  var m=molecule(scale),pts=[];
  m.at.forEach(function(a){var n=Math.round(perBig*a[3]),r=0.08*scale*a[3];fib(n,r,a).forEach(function(p){pts.push([p[0],p[1],p[2],a[3]>0.7?1.05:0.85]);});});
  m.bd.forEach(function(b){seg(m.at[b[0]],m.at[b[1]],bondN).forEach(function(p){pts.push([p[0],p[1],p[2],0.6]);});});
  var segs=m.bd.map(function(b){return [m.at[b[0]],m.at[b[1]]];});
  return {pts:pts,segs:segs};
}

var D=[];

/* 1. molecule in 3D */
D.push({title:"A molecule built from your data",text:"Points from notebooks, sensors and results settle into a turning molecule, drawn as a cloud of points.",
  N:640,make:function(r,N){var m=moleculePts(1.4,34,9);return {shapes:[{pts:sortX(fit(m.pts,N,r)),segs:m.segs}],seq:[["s",2.4],[0,8]],rot:function(t){return [t*0.35,0.3];}};}});

/* 2. crystal */
D.push({title:"A crystal taking shape",text:"The data fills in a turning crystal, layer by layer, like a material being made.",
  N:560,make:function(r,N){var pts=[],segs=[],nx=4,ny=3,nz=4,s=0.36,x,y,z;
    function P(i,j,k){return [(i-(nx-1)/2)*s,(j-(ny-1)/2)*s,(k-(nz-1)/2)*s];}
    for(x=0;x<nx;x++)for(y=0;y<ny;y++)for(z=0;z<nz;z++){var c=P(x,y,z),col=COLS[y%3];fib(10,0.045,c).forEach(function(p){pts.push([p[0],p[1],p[2],1,col]);});
      if(x<nx-1)segs.push([c,P(x+1,y,z)]);if(y<ny-1)segs.push([c,P(x,y+1,z)]);if(z<nz-1)segs.push([c,P(x,y,z+1)]);
      if(x<nx-1&&y<ny-1&&z<nz-1){var q=P(x+.5,y+.5,z+.5);fib(5,0.025,q).forEach(function(p){pts.push([p[0],p[1],p[2],0.7,CREAM]);});}}
    return {shapes:[{pts:sortX(fit(pts,N,r)),segs:segs}],seq:[["s",2.4],[0,8]],rot:function(t){return [t*0.25+0.5,0.42];}};}});

/* 3. double helix */
D.push({title:"The DNA of your lab",text:"Two strands of data, linked by what each experiment taught, wound into a turning double helix.",
  N:560,make:function(r,N){var A=200,B=200,RU=N-A-B,nr=14,per=Math.floor(RU/nr);
    function strand(x,t,ph){var a=x*2.4+t*0.8+ph;return [x,0.42*Math.cos(a),0.42*Math.sin(a)];}
    var fn=function(i,t){if(i<A){var x=-1.5+3*i/(A-1),p=strand(x,t,0);return [p[0],p[1],p[2],1,GOLD];}
      if(i<A+B){var x2=-1.5+3*(i-A)/(B-1),q=strand(x2,t,PI);return [q[0],q[1],q[2],1,TEAL];}
      var k=i-A-B,j=Math.min(nr-1,Math.floor(k/per)),m=(k%per)/(per-1),xr=-1.38+j*(2.76/(nr-1)),a=strand(xr,t,0),b=strand(xr,t,PI);
      return [a[0],a[1]+(b[1]-a[1])*m,a[2]+(b[2]-a[2])*m,0.85,(m<0.5?GOLD:TEAL)];};
    return {shapes:[{fn:fn}],seq:[["s",2.4],[0,8]],rot:function(t){return [0.45,0.2];}};}});

/* 4. network becomes a molecule */
D.push({title:"From a learning network to a molecule",text:"A neural network lights up as it learns, then folds into the molecule it has worked out.",
  N:520,make:function(r,N){var layers=[4,6,6,3],xs=[-1.1,-0.37,0.37,1.1],nodes=[],pts=[],segs=[];
    layers.forEach(function(n,l){for(var j=0;j<n;j++)nodes.push({l:l,c:[xs[l],(j-(n-1)/2)*0.3,0]});});
    nodes.forEach(function(nd){fib(16,0.055,nd.c).forEach(function(p){pts.push([p[0],p[1],p[2],1]);});});
    nodes.forEach(function(a){nodes.forEach(function(b){if(b.l===a.l+1)segs.push([a.c,b.c]);});});
    var m=moleculePts(1.1,26,7);
    var pulses=[];for(var k=0;k<22;k++)pulses.push({e:Math.floor(r()*segs.length),o:r(),sp:0.35+r()*0.4});
    return {shapes:[{pts:sortX(fit(pts,N,r)),segs:segs,extra:function(ctx,v,t,f){if(f<0.3)return;ctx.fillStyle=rgba(CREAM,(0.9*f));
        pulses.forEach(function(p){var u=(t*p.sp+p.o)%1,e=segs[p.e],q=[e[0][0]+(e[1][0]-e[0][0])*u,e[0][1]+(e[1][1]-e[0][1])*u,0],s=v.proj(q,true);ctx.beginPath();ctx.arc(s[0],s[1],2.4*v.u,0,2*PI);ctx.fill();});}},
      {pts:sortX(fit(m.pts,N,r)),segs:m.segs}],
      seq:[["s",2.2],[0,6.5],[1,6.5]],rot:function(t,ph){return ph===1?[t*0.35,0.3]:[Math.sin(t*0.3)*0.25,0.1];}};}});

/* 5. electrolyser */
D.push({title:"An electrolyser at work",text:"The points build a cell and its two electrodes, then rise as hydrogen on one side and oxygen on the other.",
  N:560,make:function(r,N){var st=[];
    st=st.concat(tag(seg([-1.25,-0.55,0],[-1.25,0.8,0],22),1,DIM),tag(seg([1.25,-0.55,0],[1.25,0.8,0],22),1,DIM),tag(seg([-1.25,0.8,0],[1.25,0.8,0],40),1,DIM));
    st=st.concat(tag(seg([-1.22,-0.45,0],[1.22,-0.45,0],44),0.6,TEAL));
    for(var zi=0;zi<5;zi++)for(var yi=0;yi<12;yi++){var z=(zi-2)*0.09,y=-0.6+yi*0.11;st.push([-0.6,y,z,0.9,TEAL]);st.push([0.6,y,z,0.9,GOLD]);}
    for(var yy=0;yy<20;yy++)for(var zz=0;zz<2;zz++)st.push([0,-0.5+yy*0.065,(zz-0.5)*0.12,0.6,CREAM]);
    st=st.concat(tag(seg([-0.6,-0.6,0],[-0.6,-0.95,0],6),0.8,CREAM),tag(seg([0.6,-0.6,0],[0.6,-0.95,0],6),0.8,CREAM),tag(seg([-0.6,-0.95,0],[-0.15,-0.95,0],8),0.8,CREAM),tag(seg([0.15,-0.95,0],[0.6,-0.95,0],8),0.8,CREAM));
    st=st.concat(tag(rect(-0.15,-1.03,0.15,-0.87,0.06),0.8,LEAF));
    var S=st.length,B=N-S,bub=[];for(var k=0;k<B;k++){var h=k%3!==2;bub.push({h:h,x:(h?-0.6:0.6)+(h?-1:1)*(0.06+r()*0.22),z:(r()-0.5)*0.45,o:r(),sp:0.18+r()*0.12,w:r()*6});}
    var fn=function(i,t){if(i<S)return st[i];var b=bub[i-S],u=(t*b.sp+b.o)%1,y=0.75-u*1.2;
      return [b.x+0.03*Math.sin(t*3+b.w),y,b.z,b.h?0.75:1.15,b.h?TEAL:GOLD];};
    return {shapes:[{fn:fn,extra:function(ctx,v,t,f){ctx.font=(15*v.u)+"px system-ui,sans-serif";ctx.textAlign="center";ctx.fillStyle=rgba(CREAM,f);
      var a=v.proj([-0.75,-0.62,0],true),b=v.proj([0.75,-0.62,0],true);ctx.fillText("H\u2082",a[0]-40*v.u,a[1]);ctx.fillText("O\u2082",b[0]+40*v.u,b[1]);}}],
      seq:[["s",2.2],[0,9]],rot:function(t){return [Math.sin(t*0.35)*0.35,0.12];}};}});

/* 6. production line */
D.push({title:"A production line the model watches",text:"Mixed data flows through each step of a line and comes out as one consistent product, while the model reads every step.",
  N:560,make:function(r,N){var st=[];
    st=st.concat(tag(circle([-1.05,0.15,0],0.22,30),1,DIM));
    st=st.concat(tag(rect(-0.52,-0.25,-0.18,0.4,0.06),1,DIM));
    st=st.concat(tag(rect(0.15,-0.05,0.65,0.38,0.06),1,DIM));
    for(var h=0;h<3;h++)for(var k=0;k<9;k++){var x=0.25+h*0.15+0.03*Math.sin(k*1.2);st.push([x,-0.12-k*0.03,0,0.6,GOLD]);}
    for(var b=0;b<3;b++)st=st.concat(tag(rect(0.95,0.32-b*0.14,1.35,0.42-b*0.14,0.07),0.9,GOLD));
    var model=fib(24,0.09,[0,-0.78,0]);st=st.concat(tag(model,0.9,CREAM));
    var S=st.length,F=N-S,fl=[];for(var i=0;i<F;i++)fl.push({o:i/F+r()*0.004,w:r()*7,c:COLS[i%3]});
    var units=[[-1.05,-0.07],[-0.35,-0.25],[0.4,-0.05],[1.15,0.0]];
    var fn=function(i,t){if(i<S)return st[i];var p=fl[i-S],u=(t*0.06+p.o)%1,x=-1.6+u*2.9,y=0.15+0.07*Math.sin(u*38+p.w),z=0.08*Math.sin(u*17+p.w);
      if(x>0.9){var q=(x-0.9)/0.5;y=0.37-((p.w*13|0)%3)*0.14+0.02*Math.sin(p.w);x=0.95+((p.o*997)%1)*0.4;}
      var c=u<0.42?p.c:(u<0.62?LEAF:GOLD);return [x,y,z,0.8,c];};
    return {shapes:[{fn:fn,extra:function(ctx,v,t,f){var m=v.proj([0,-0.78,0],true);units.forEach(function(un,k){var s=v.proj([un[0],un[1],0],true);
        ctx.strokeStyle=rgba(LINE,(0.25*f));ctx.lineWidth=1*v.u;ctx.beginPath();ctx.moveTo(s[0],s[1]);ctx.lineTo(m[0],m[1]);ctx.stroke();
        var u=(t*0.5+k*0.25)%1;ctx.fillStyle=rgba(GOLD,(f*(1-u)));ctx.beginPath();ctx.arc(s[0]+(m[0]-s[0])*u,s[1]+(m[1]-s[1])*u,2.6*v.u,0,2*PI);ctx.fill();});}}],
      seq:[["s",2.2],[0,9]],rot:function(t){return [Math.sin(t*0.3)*0.2,0.1];}};}});

/* 7. knowledge graph */
D.push({title:"A web of what you know",text:"Each point links to its nearest neighbours. The web pulls together into a sphere, then into a molecule.",
  N:340,graph:true,make:function(r,N){var sph=fib(N,0.82).map(function(p){return [p[0],p[1],p[2],1];});var m=moleculePts(1.05,20,6);
    return {shapes:[{pts:sph},{pts:sortX(fit(m.pts,N,r)),segs:m.segs}],seq:[["s",2.4],[0,6.5],[1,6.5]],rot:function(t){return [t*0.3,0.3];}};}});

/* 8. energy landscape */
D.push({title:"Finding the best recipe in fewer tries",text:"Your results map out a landscape. Each bright mark is one experiment, and the model heads for the lowest point in a few steps.",
  N:576,make:function(r,N){var n=24,pts=[];function h(x,z){return -0.55*Math.exp(-((x-0.45)*(x-0.45)+(z+0.3)*(z+0.3))/0.12)-0.3*Math.exp(-((x+0.6)*(x+0.6)+(z-0.45)*(z-0.45))/0.15)+0.06*Math.sin(3.3*x)*Math.cos(3.1*z);}
    for(var a=0;a<n;a++)for(var b=0;b<n;b++){var x=-1.25+2.5*a/(n-1),z=-0.95+1.9*b/(n-1),y=h(x,z),c=y<-0.3?LEAF:(y<-0.05?TEAL:GOLD);pts.push([x*0.8,(0.0-y)*0.8,z*0.8,0.8,c]);}
    var path=[[-1,-0.9],[-0.55,0.45],[0.1,0.1],[0.75,-0.65],[0.5,-0.25],[0.45,-0.3]].map(function(p){return [p[0]*0.8,(-h(p[0],p[1]))*0.8-0.04,p[1]*0.8];});
    return {shapes:[{pts:pts,extra:function(ctx,v,t,f,pt){if(f<0.5)return;var k=Math.min(path.length,Math.floor((pt-2.5)/0.9)+1);if(k<1)return;
        ctx.strokeStyle=rgba(CREAM,0.6);ctx.lineWidth=1.3*v.u;ctx.beginPath();for(var i=0;i<k;i++){var s=v.proj(path[i]);if(i)ctx.lineTo(s[0],s[1]);else ctx.moveTo(s[0],s[1]);}ctx.stroke();
        for(i=0;i<k;i++){var q=v.proj(path[i]),last=i===path.length-1;ctx.fillStyle=last?rgba(CREAM,1):rgba(CREAM,0.75);ctx.beginPath();ctx.arc(q[0],q[1],(last?5:3.2)*v.u,0,2*PI);ctx.fill();
          if(last){ctx.strokeStyle=rgba(GOLD,(0.5+0.5*Math.sin(t*4)));ctx.beginPath();ctx.arc(q[0],q[1],10*v.u,0,2*PI);ctx.stroke();}}}}],
      seq:[["s",2.2],[0,9.5]],rot:function(t){return [0.35+0.25*Math.sin(t*0.15),0.6];}};}});

/* 9. battery loop */
D.push({title:"From battery, back to battery",text:"A battery breaks down into its materials, which circle round and come back together as a new battery.",
  N:560,make:function(r,N){var bat=[];bat=bat.concat(tag(rect(-0.42,-0.62,0.42,0.78,0.045),1));bat=bat.concat(tag(rect(-0.15,-0.76,0.15,-0.62,0.045),1));
    for(var k=0;k<4;k++){for(var x=0;x<14;x++)for(var y=0;y<3;y++)bat.push([-0.33+x*0.051,0.62-k*0.27-y*0.05,0,0.9,k<2?LEAF:(k<3?TEAL:GOLD)]);}
    var ring=[];for(var i=0;i<N;i++)ring.push({a:2*PI*i/N+r()*0.05,rr:0.78+0.07*gauss(r),z:0.08*gauss(r)});
    var fn=function(i,t){var q=ring[i],a=q.a+t*0.45;return [q.rr*Math.cos(a),q.rr*Math.sin(a)*0.92,q.z,0.85];};
    var B=sortX(fit(bat,N,r));
    return {shapes:[{pts:B},{fn:fn}],seq:[["s",2],[0,4.5],[1,5],[0,4.5]],rot:function(t,ph){return [ph===0?Math.sin(t*0.5)*0.3:0,0.15];}};}});

/* 10. data sphere to flask */
D.push({title:"From a sphere of data to a flask",text:"A turning sphere of data reshapes into a flask, with bubbles rising through the liquid as the experiment runs.",
  N:600,make:function(r,N){var sph=fib(N,0.8).map(function(p){return [p[0],p[1],p[2],1];});var fl=[];
    function rad(y){return y<-0.45?0.13:0.13+(y+0.45)/1.1*0.55;}
    for(var yi=0;yi<=22;yi++){var y=-0.92+yi*(1.57/22),R=rad(y),n=Math.max(8,Math.round(R*55));circle([0,y,0],R,n,"xz").forEach(function(p){fl.push([p[0],p[1],p[2],0.85,y>0.2?TEAL:LEAF]);});}
    [0.3,0.55].forEach(function(R){circle([0,0.65,0],R,Math.round(R*50),"xz").forEach(function(p){fl.push([p[0],p[1],p[2],0.8,TEAL]);});});
    circle([0,0.2,0],rad(0.2)*0.95,40,"xz").forEach(function(p){fl.push([p[0],p[1],p[2],0.8,CREAM]);});
    var S=fl.length,bub=[];for(var k=0;k<N-S;k++)bub.push({x:(r()-0.5)*0.7,z:(r()-0.5)*0.7,o:r(),sp:0.2+r()*0.2});
    var fn=function(i,t){if(i<S)return fl[i];var b=bub[i-S],u=(t*b.sp+b.o)%1,y=0.6-u*0.4,lim=rad(y)*0.85,s=Math.min(1,lim/Math.max(0.01,Math.hypot(b.x,b.z)));return [b.x*s,y,b.z*s,0.65,GOLD];};
    return {shapes:[{pts:sph},{fn:fn}],seq:[["s",2.2],[0,5.5],[1,7]],rot:function(t){return [t*0.4,0.28];}};}});


/* lab setup: heated flask, packed column, gauge and beaker, with bubbles */
function labShape(r,N){
  function L(x,y){return [(x-770)/115,(y-147)/115,0];}
  var st=[];
  function ln(pts,size,col,step){for(var i=0;i<pts.length-1;i++){var a=L(pts[i][0],pts[i][1]),b=L(pts[i+1][0],pts[i+1][1]),n=Math.max(2,Math.round(Math.hypot(pts[i+1][0]-pts[i][0],pts[i+1][1]-pts[i][1])/(step||6)));
    if(i===0)st.push([a[0],a[1],0,size,col]);seg(a,b,n).concat([b]).forEach(function(p){st.push([p[0],p[1],0,size,col]);});}}
  function arcL(cx,cy,rr,a0,a1,size,col){var n=Math.round(Math.abs(a1-a0)*PI/180*rr/6);for(var i=0;i<=n;i++){var a=(a0+(a1-a0)*i/n)*PI/180,q=L(cx+rr*Math.cos(a),cy+rr*Math.sin(a));st.push([q[0],q[1],0,size,col]);}}
  arcL(640,170,38,-60,240,1,TEAL);
  ln([[621,137],[621,96]],1,TEAL);ln([[659,137],[659,96]],1,TEAL);
  ln([[605,222],[675,222]],1,GOLD);ln([[605,236],[675,236]],1,GOLD);
  [[612,229],[668,229]].forEach(function(k){var q=L(k[0],k[1]);st.push([q[0],q[1],0,1.6,GOLD]);});
  ln([[612,178],[668,178]],0.8,LEAF,8);
  ln([[640,96],[640,58],[770,58],[770,74]],1,TEAL);
  ln([[752,74],[752,204]],1,TEAL);ln([[788,74],[788,204]],1,TEAL);ln([[752,74],[788,74]],1,TEAL);ln([[752,204],[788,204]],1,TEAL);
  for(var yy=92;yy<200;yy+=16)[762,778].forEach(function(xx){var q=L(xx+(((yy/16)|0)%2?4:-4),yy);st.push([q[0],q[1],0,1.3,LEAF]);});
  ln([[770,204],[770,216],[818,216],[818,132],[893,132],[893,168]],1,TEAL);
  ln([[850,150],[856,236],[930,236],[936,150]],1,TEAL);
  ln([[854,190],[932,190]],0.8,LEAF,8);
  ln([[788,100],[858,100]],1,TEAL);
  arcL(882,92,24,0,360,1,GOLD);ln([[882,92],[896,80]],1,GOLD,5);
  [18,30,24,40].forEach(function(h,i){ln([[924+i*14,70],[924+i*14,70-h]],0.9,GOLD,7);});
  var S=st.length,bub=[];for(var k=0;k<Math.max(0,N-S);k++){var inF=k%2===0;bub.push({f:inF,x:inF?620+r()*40:862+r()*62,o:r(),sp:0.25+r()*0.25,w:r()*6});}
  var drop=L(893,176);
  var fn=function(i,t){if(i<S)return st[i];var b=bub[i-S],u=(t*b.sp+b.o)%1,y=b.f?200-u*20:232-u*40,x=b.x+2*Math.sin(t*3+b.w);
    if(b.f&&u>0.92){var q=L(640,200-u*130);return [q[0],q[1],0,0.6,LEAF];}var q2=L(x,y);return [q2[0],q2[1],0,0.6,LEAF];};
  return {fn:fn};
}

/* 11. the full cycle: molecule, lab setup, battery, hydrogen, DNA */
D.push({title:"Molecule, lab, battery, hydrogen and DNA",text:"The data settles into a molecule, then a lab setup, a battery, an electrolyser making hydrogen and a double helix.",
  N:620,make:function(r,N){
    var mol=D[0].make(r,N).shapes[0],bat=D[8].make(r,N).shapes[0],h2=D[4].make(r,N).shapes[0],dna=D[2].make(r,N).shapes[0],lb=labShape(r,N);
    mol.cap="Molecule";lb.cap="Lab setup";bat.cap="Battery";h2.cap="Hydrogen";dna.cap="The DNA of your lab";
    var rots=[function(t){return [t*0.35,0.3];},function(t){return [Math.sin(t*0.35)*0.22,0.08];},function(t){return [Math.sin(t*0.5)*0.3,0.15];},function(t){return [Math.sin(t*0.35)*0.3,0.12];},function(t){return [0.45,0.2];}];
    return {shapes:[mol,lb,bat,h2,dna],seq:[["s",2.2],[0,6.5],[1,6.5],[2,5.5],[3,7],[4,7]],rot:function(t,ph){return rots[ph](t);}};}});


/* ---- more molecules and crystals ---- */
function fullerene(){var ph=(1+Math.sqrt(5))/2,base=[[0,1,3*ph],[1,2+ph,2*ph],[ph,2,2*ph+1]],V=[];
  base.forEach(function(b){for(var c=0;c<3;c++){var q=[b[c%3],b[(c+1)%3],b[(c+2)%3]];
    for(var sx=-1;sx<=1;sx+=2)for(var sy=-1;sy<=1;sy+=2)for(var sz=-1;sz<=1;sz+=2){var p=[q[0]*sx,q[1]*sy,q[2]*sz];
      if(!V.some(function(v){return Math.abs(v[0]-p[0])+Math.abs(v[1]-p[1])+Math.abs(v[2]-p[2])<1e-6;}))V.push(p);}}});
  var k=0.82/Math.hypot(V[0][0],V[0][1],V[0][2]);V=V.map(function(v){return [v[0]*k,v[1]*k,v[2]*k];});
  var pts=[],segs=[];V.forEach(function(v,i){fib(6,0.032,v).forEach(function(p){pts.push([p[0],p[1],p[2],1,COLS[i%3]]);});});
  for(var i=0;i<V.length;i++)for(var j=i+1;j<V.length;j++){var d=Math.hypot(V[i][0]-V[j][0],V[i][1]-V[j][1],V[i][2]-V[j][2]);
    if(d<2.1*k){segs.push([V[i],V[j]]);seg(V[i],V[j],4).forEach(function(p){pts.push([p[0],p[1],p[2],0.55]);});}}
  return {pts:pts,segs:segs};}
function octaComplex(){var pts=[],segs=[],C=[0,0,0],dirs=[[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]];
  fib(46,0.14,C).forEach(function(p){pts.push([p[0],p[1],p[2],1.2,GOLD]);});
  var L=dirs.map(function(d){return [d[0]*0.52,d[1]*0.52,d[2]*0.52];});
  L.forEach(function(l,i){fib(18,0.07,l).forEach(function(p){pts.push([p[0],p[1],p[2],1,TEAL]);});segs.push([C,l]);seg(C,l,8).forEach(function(p){pts.push([p[0],p[1],p[2],0.6]);});
    var d=dirs[i],perp=Math.abs(d[1])>0.5?[1,0,0]:[0,1,0];
    [-1,1].forEach(function(sg){var o=[d[0]*0.8+perp[0]*0.17*sg,d[1]*0.8+perp[1]*0.17*sg,d[2]*0.8+perp[2]*0.17*sg];
      fib(8,0.045,o).forEach(function(p){pts.push([p[0],p[1],p[2],0.85,LEAF]);});segs.push([l,o]);seg(l,o,4).forEach(function(p){pts.push([p[0],p[1],p[2],0.5]);});});});
  for(var a=0;a<6;a++)for(var b=a+1;b<6;b++){if(Math.abs(dirs[a][0]+dirs[b][0])+Math.abs(dirs[a][1]+dirs[b][1])+Math.abs(dirs[a][2]+dirs[b][2])>0.5)segs.push([L[a],L[b]]);}
  return {pts:pts,segs:segs};}
function layered(){var pts=[],segs=[],a=0.27,R=0.74,lay=[-0.42,0,0.42];
  lay.forEach(function(y,li){var off=li%2?[a/2,a/(2*Math.sqrt(3))]:[0,0],at=[];
    for(var i=-6;i<=6;i++)for(var j=-6;j<=6;j++)[[0,0],[a/2,a/(2*Math.sqrt(3))]].forEach(function(bs){
      var x=i*a+j*a/2+bs[0]+off[0],z=j*a*Math.sqrt(3)/2+bs[1]+off[1];if(x*x+z*z<R*R)at.push([x,y,z]);});
    var col=COLS[li%3];at.forEach(function(p){pts.push([p[0],p[1],p[2],1.7,col]);});
    var bl=a/Math.sqrt(3);for(var m=0;m<at.length;m++)for(var n=m+1;n<at.length;n++){var d=Math.hypot(at[m][0]-at[n][0],at[m][2]-at[n][2]);
      if(Math.abs(d-bl)<0.01){segs.push([at[m],at[n]]);var mid=[(at[m][0]+at[n][0])/2,y,(at[m][2]+at[n][2])/2];seg(at[m],at[n],3).forEach(function(q){pts.push([q[0],q[1],q[2],0.55,col]);});}}});
  return {pts:pts,segs:segs};}
function rockSalt(){var pts=[],segs=[],n=4,s=0.3;function P(i,j,k){return [(i-(n-1)/2)*s,(j-(n-1)/2)*s,(k-(n-1)/2)*s];}
  for(var i=0;i<n;i++)for(var j=0;j<n;j++)for(var k=0;k<n;k++){var c=P(i,j,k),big=(i+j+k)%2===0;
    fib(big?11:5,big?0.06:0.035,c).forEach(function(p){pts.push([p[0],p[1],p[2],big?1.1:0.8,big?GOLD:TEAL]);});
    if(i<n-1)segs.push([c,P(i+1,j,k)]);if(j<n-1)segs.push([c,P(i,j+1,k)]);if(k<n-1)segs.push([c,P(i,j,k+1)]);}
  return {pts:pts,segs:segs};}


/* ---------- 3D plant and lab drawings made of points ---------- */
function Kit(){var S=[],G=[];var K={S:S,G:G,noSeg:false,
  add:function(p,sz,c){S.push([p[0],p[1],p[2],sz||1,c||TEAL]);},
  line:function(a,b,st,sz,c){if(!K.noSeg)G.push([a,b]);var n=Math.max(1,Math.round(Math.hypot(b[0]-a[0],b[1]-a[1],b[2]-a[2])/((st||0.05)*K.sp)));for(var i=0;i<=n;i++){var t=i/n;K.add([a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t,a[2]+(b[2]-a[2])*t],sz,c);}},
  poly:function(arr,st,sz,c){for(var i=0;i<arr.length-1;i++)K.line(arr[i],arr[i+1],st,sz,c);},
  ring:function(c,r,plane,st,sz,col){function at(a){var u=r*Math.cos(a),v=r*Math.sin(a);return plane==="xz"?[c[0]+u,c[1],c[2]+v]:plane==="yz"?[c[0],c[1]+u,c[2]+v]:[c[0]+u,c[1]+v,c[2]];}
    var ns=Math.max(10,Math.round(2*PI*r/0.03));if(!K.noSeg)for(var q=0;q<ns;q++)G.push([at(2*PI*q/ns),at(2*PI*(q+1)/ns)]);
    var n=Math.max(6,Math.round(2*PI*r/((st||0.05)*K.sp)));for(var i=0;i<n;i++)K.add(at(2*PI*i/n),sz,col);},
  cylV:function(x,yt,yb,z,r,o){o=o||{};var nr=o.rings||Math.max(2,Math.round((yb-yt)/0.12));for(var i=0;i<=nr;i++)K.ring([x,yt+(yb-yt)*i/nr,z],r,"xz",o.st||0.055,o.sz||0.9,o.c);
    [0,1,2,3].forEach(function(k){var a=k*PI/2+PI/4;K.line([x+r*Math.cos(a),yt,z+r*Math.sin(a)],[x+r*Math.cos(a),yb,z+r*Math.sin(a)],o.st||0.055,o.sz||0.9,o.c);});
    if(o.dome){for(var d=1;d<=3;d++){var rr=r*Math.cos(d*PI/8),yy=yt-r*0.55*Math.sin(d*PI/8);K.ring([x,yy,z],rr,"xz",o.st||0.055,o.sz||0.9,o.c);}}
    if(o.cone){for(var e=1;e<=4;e++){var f=e/4;K.ring([x,yb+(o.cone-yb)*f,z],r*(1-f*0.85),"xz",o.st||0.055,o.sz||0.9,o.c);}}
    if(o.legs){[0,1,2,3].forEach(function(k){var a=k*PI/2+PI/4;K.line([x+r*0.9*Math.cos(a),o.cone||yb,z+r*0.9*Math.sin(a)],[x+r*1.1*Math.cos(a),o.legs,z+r*1.1*Math.sin(a)],0.06,0.7,DIM);});}},
  cylX:function(x0,x1,y,z,r,o){o=o||{};var nr=o.rings||Math.max(2,Math.round((x1-x0)/0.1));for(var i=0;i<=nr;i++)K.ring([x0+(x1-x0)*i/nr,y,z],r,"yz",o.st||0.055,o.sz||0.9,o.c);
    [0,1,2,3].forEach(function(k){var a=k*PI/2+PI/4;K.line([x0,y+r*Math.cos(a),z+r*Math.sin(a)],[x1,y+r*Math.cos(a),z+r*Math.sin(a)],o.st||0.055,o.sz||0.9,o.c);});},
  box:function(x0,x1,y0,y1,z0,z1,st,sz,c){var V=[[x0,y0,z0],[x1,y0,z0],[x1,y1,z0],[x0,y1,z0],[x0,y0,z1],[x1,y0,z1],[x1,y1,z1],[x0,y1,z1]];
    [[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,4],[1,5],[2,6],[3,7]].forEach(function(e){K.line(V[e[0]],V[e[1]],st||0.055,sz,c);});},
  rectYZ:function(x,y0,y1,z0,z1,st,sz,c){K.poly([[x,y0,z0],[x,y0,z1],[x,y1,z1],[x,y1,z0],[x,y0,z0]],st,sz,c);},
  floor:function(x0,x1,z0,z1,y){K.noSeg=true;K.poly([[x0,y,z0],[x1,y,z0],[x1,y,z1],[x0,y,z1],[x0,y,z0]],0.07,0.6,DIM);
    for(var x=x0+0.3;x<x1-0.05;x+=0.3)K.line([x,y,z0],[x,y,z1],0.14,0.45,DIM);K.noSeg=false;},
  sphere:function(c,r,n,sz,col){fib(n,r,c).forEach(function(p){K.add(p,sz||0.9,col);});}
};K.sp=3.4;return K;}
function Path(pts){var L=[0];for(var i=1;i<pts.length;i++)L.push(L[i-1]+Math.hypot(pts[i][0]-pts[i-1][0],pts[i][1]-pts[i-1][1],pts[i][2]-pts[i-1][2]));
  var T=L[L.length-1];return function(u){var d=u*T,i=1;while(i<L.length-1&&L[i]<d)i++;var f=(d-L[i-1])/Math.max(1e-6,L[i]-L[i-1]),a=pts[i-1],b=pts[i];return [a[0]+(b[0]-a[0])*f,a[1]+(b[1]-a[1])*f,a[2]+(b[2]-a[2])*f];};}
/* static points, moving parts and flow along pipes, packed into exactly N points */
function plant(r,N,K,movers,paths,sensors){var st=K.S,M=movers.reduce(function(a,m){return a+m.n;},0),room=N-M-Math.max(60,Math.round(N*0.12));
  if(st.length>room){var keep=[];for(var i=0;i<room;i++)keep.push(st[Math.floor(i*st.length/room)]);st=keep;}
  var S=st.length,F=Math.min(N-S-M,Math.round(N*0.16),K.flowMax||1e9),DUP=N-S-M-F,parts=[],W=paths.reduce(function(a,p){return a+(p.w||1);},0),acc=0;
  paths.forEach(function(p,k){var n=k===paths.length-1?F-acc:Math.round(F*(p.w||1)/W);acc+=n;var f=Path(p.pts);for(var j=0;j<n;j++)parts.push({f:f,o:j/n+r()*0.02,sp:p.sp||0.18,c:p.c,sz:p.sz||0.8,j:(r()-0.5)*0.02});});
  var cacheT=null,cache=[];
  return {kind:"plant",sensors:sensors||[],segs:K.G,la:0.62,fn:function(i,t){if(i<S)return st[i];if(i>=N-DUP)return st[(i*7)%S];
    if(i<S+M){if(t!==cacheT){cacheT=t;cache=[];movers.forEach(function(m){cache=cache.concat(m.gen(t));});}return cache[i-S]||st[0];}
    var p=parts[i-S-M];if(!p)return st[0];var q=p.f((t*p.sp+p.o)%1);return [q[0]+p.j,q[1]+p.j,q[2],p.sz,p.c];}};}

function h2Plant(r,N){var K=Kit(),G=0.75;K.floor(-1.35,1.5,-0.5,0.5,G);
  for(var i=0;i<11;i++){var x=-1.2+i*0.09;K.rectYZ(x,0.05,0.55,-0.22,0.22,0.06,0.75,i===0||i===10?GOLD:TEAL);}
  [[0.05,-0.22],[0.05,0.22],[0.55,-0.22],[0.55,0.22]].forEach(function(c){K.line([-1.25,c[0],c[1]],[-0.25,c[0],c[1]],0.06,0.7,GOLD);});
  K.line([-1.2,0.55,0],[-1.2,G,0],0.06,0.6,DIM);K.line([-0.3,0.55,0],[-0.3,G,0],0.06,0.6,DIM);
  K.cylV(0.12,-0.3,0.4,-0.18,0.12,{dome:true,legs:G});K.cylV(0.45,-0.3,0.4,0.18,0.12,{dome:true,legs:G});
  K.cylX(0.75,1.05,0.55,0,0.09,{rings:4});K.box(0.62,0.75,0.47,0.63,-0.08,0.08,0.05,0.7,GOLD);
  K.sphere([1.3,0.15,-0.22],0.2,70,0.9,TEAL);K.sphere([1.3,0.15,0.24],0.2,70,0.9,TEAL);
  [[-0.22],[0.24]].forEach(function(z){[[-0.12,-0.12],[0.12,-0.12],[-0.12,0.12],[0.12,0.12]].forEach(function(o){K.line([1.3+o[0],0.28,z[0]+o[1]],[1.3+o[0],G,z[0]+o[1]],0.07,0.6,DIM);});});
  var p1=[[-0.75,0.05,-0.1],[-0.75,-0.5,-0.1],[0.12,-0.5,-0.1],[0.12,-0.5,-0.18],[0.12,-0.38,-0.18]],
      p2=[[-0.65,0.05,0.1],[-0.65,-0.6,0.1],[0.45,-0.6,0.1],[0.45,-0.6,0.18],[0.45,-0.38,0.18]],
      p3=[[0.12,0.4,-0.18],[0.12,0.55,-0.18],[0.75,0.55,-0.0]],p4=[[1.05,0.55,0],[1.3,0.55,0],[1.3,0.35,-0.22]];
  K.poly(p1,0.05,0.6,DIM);K.poly(p2,0.05,0.6,DIM);K.poly(p3,0.05,0.6,DIM);K.poly(p4,0.05,0.6,DIM);
  return plant(r,N,K,[],[{pts:p1,c:LEAF,w:1.2,sp:0.3},{pts:p2,c:GOLD,w:0.8,sp:0.3},{pts:p3,c:LEAF,w:0.5,sp:0.35},{pts:p4,c:LEAF,w:0.5,sp:0.35}],[[-0.75,0.3,0.23],[0.12,-0.3,-0.06],[0.45,-0.3,0.3],[0.9,0.46,0.09],[1.3,-0.06,-0.1]]);}

function recyclePlant(r,N){var K=Kit(),G=0.75;K.floor(-1.45,1.45,-0.45,0.45,G);
  var hp=[[-1.4,-0.35],[-1.04,-0.35]];K.poly([[-1.4,-0.35,-0.18],[-1.04,-0.35,-0.18],[-1.04,-0.35,0.18],[-1.4,-0.35,0.18],[-1.4,-0.35,-0.18]],0.05,0.8,TEAL);
  K.poly([[-1.3,0,-0.08],[-1.14,0,-0.08],[-1.14,0,0.08],[-1.3,0,0.08],[-1.3,0,-0.08]],0.05,0.8,TEAL);
  [[-1.4,-0.18,-1.3,-0.08],[-1.04,-0.18,-1.14,-0.08],[-1.04,0.18,-1.14,0.08],[-1.4,0.18,-1.3,0.08]].forEach(function(e){K.line([e[0],-0.35,e[1]],[e[2],0,e[3]],0.05,0.8,TEAL);});
  K.box(-1.36,-1.08,0,0.3,-0.14,0.14,0.05,0.8,GOLD);K.line([-1.3,0.3,0],[-1.3,G,0],0.06,0.6,DIM);K.line([-1.14,0.3,0],[-1.14,G,0],0.06,0.6,DIM);
  var cv0=[-1.05,0.4],cv1=[-0.5,-0.15];[-0.07,0.07].forEach(function(z){K.line([cv0[0],cv0[1],z],[cv1[0],cv1[1],z],0.05,0.7,DIM);});
  K.line([-0.95,0.4,0],[-0.95,G,0],0.07,0.5,DIM);K.line([-0.6,-0.05,0],[-0.6,G,0],0.07,0.5,DIM);
  var X=[-0.3,0.12];X.forEach(function(x){K.cylV(x,-0.05,0.45,0,0.16,{legs:G});K.box(x-0.05,x+0.05,-0.2,-0.08,-0.05,0.05,0.04,0.8,GOLD);K.line([x,-0.08,0],[x,0.33,0],0.04,0.7,GOLD);});
  for(var i=0;i<12;i++)K.rectYZ(0.5+i*0.035,0.15,0.45,-0.15,0.15,0.06,0.75,TEAL);
  K.line([0.46,0.1,-0.17],[0.94,0.1,-0.17],0.05,0.7,GOLD);K.line([0.46,0.1,0.17],[0.94,0.1,0.17],0.05,0.7,GOLD);K.line([0.48,0.45,0],[0.48,G,0],0.07,0.5,DIM);K.line([0.92,0.45,0],[0.92,G,0],0.07,0.5,DIM);
  K.cylV(1.25,-0.25,0.2,0,0.14,{cone:0.42,legs:G});
  var p1=[[-0.3,-0.05,0.08],[-0.3,-0.3,0.08],[0.12,-0.3,0.08],[0.12,-0.05,0.08]],p2=[[0.12,0.45,0.1],[0.12,0.55,0.1],[0.5,0.55,0.1],[0.5,0.45,0.1]],p3=[[0.94,0.3,0],[1.05,0.3,0],[1.05,-0.4,0],[1.25,-0.4,0],[1.25,-0.25,0]];
  K.poly(p1,0.05,0.6,DIM);K.poly(p2,0.05,0.6,DIM);K.poly(p3,0.05,0.6,DIM);
  var belt=[[cv0[0],cv0[1]-0.03,0],[cv1[0],cv1[1]-0.03,0],[-0.3,-0.06,0]];
  var mov=[{n:24,gen:function(t){var o=[];X.forEach(function(x,k){for(var b=0;b<2;b++)for(var j=1;j<=6;j++){var a=t*3+b*PI+k,rr=j*0.022;o.push([x+rr*Math.cos(a),0.33,rr*Math.sin(a),0.9,GOLD]);}});return o;}}];
  return plant(r,N,K,mov,[{pts:belt,c:LEAF,w:1,sp:0.22,sz:1},{pts:p1,c:GOLD,w:0.6,sp:0.3},{pts:p2,c:GOLD,w:0.6,sp:0.3},{pts:p3,c:LEAF,w:0.7,sp:0.3}],[[-1.22,0.15,0.14],[-0.3,0.15,0.16],[0.12,0.15,0.16],[0.72,0.1,0.17],[1.25,0.0,0.14]]);}

function refinery(r,N){var K=Kit(),G=0.75;K.floor(-1.45,1.45,-0.45,0.45,G);
  var cx=-0.15;K.cylV(cx,-0.8,0.55,0,0.13,{rings:13,dome:true});K.line([cx-0.12,0.55,0],[cx-0.14,G,0],0.06,0.6,DIM);K.line([cx+0.12,0.55,0],[cx+0.14,G,0],0.06,0.6,DIM);
  for(var y=-0.7;y<0.5;y+=0.1)K.ring([cx,y,0],0.06,"xz",0.05,0.6,GOLD);
  K.cylX(0.2,0.65,-0.82,0,0.08,{rings:5});K.cylX(0.25,0.6,-0.4,0,0.07,{rings:4});K.cylX(0.1,0.55,0.55,0,0.09,{rings:5});
  K.cylV(-1.2,0.0,0.6,0,0.15,{dome:true,legs:G});K.cylX(-0.9,-0.45,0.3,0,0.07,{rings:5});
  K.cylV(0.95,-0.1,0.55,0,0.14,{dome:true,legs:G});K.cylV(1.3,-0.1,0.55,0,0.14,{dome:true,legs:G});
  var pf=[[-1.2,0.6,0],[-1.2,0.68,0],[-0.95,0.68,0],[-0.95,0.3,0],[-0.9,0.3,0]],pf2=[[-0.45,0.3,0],[cx-0.13,0.0,0]],
      top=[[cx,-0.88,0],[cx,-0.95,0],[0.2,-0.95,0],[0.2,-0.82,0]],cond=[[0.65,-0.82,0],[0.72,-0.82,0],[0.72,-0.4,0],[0.6,-0.4,0]],
      refl=[[0.25,-0.4,0],[cx+0.13,-0.6,0]],prod=[[0.6,-0.36,0.04],[0.95,-0.36,0.04],[0.95,-0.15,0.04]],
      bot=[[cx,0.55,0.05],[cx,0.62,0.05],[0.1,0.62,0.05],[0.1,0.55,0.05]],btm=[[0.55,0.55,0],[1.3,0.55,0],[1.3,0.5,0]],
      vap=[[cx,0.5,0.02],[cx,-0.78,0.02]],liq=[[cx,-0.75,-0.03],[cx,0.5,-0.03]];
  [pf,pf2,top,cond,refl,prod,bot,btm].forEach(function(p){K.poly(p,0.05,0.6,DIM);});
  return plant(r,N,K,[],[{pts:vap,c:GOLD,w:1.1,sp:0.35},{pts:liq,c:LEAF,w:0.7,sp:0.3},{pts:pf.concat(pf2),c:LEAF,w:0.6,sp:0.25},{pts:top.concat(cond),c:GOLD,w:0.5,sp:0.3},{pts:prod,c:LEAF,w:0.3,sp:0.3},{pts:bot.concat(btm),c:GOLD,w:0.5,sp:0.25}],[[-0.15,-0.65,0.13],[-0.15,0.0,0.13],[0.42,-0.82,0.08],[0.32,0.55,0.09],[0.95,0.1,0.14]]);}

function kilnLine(r,N){var K=Kit(),G=0.75;K.floor(-1.45,1.45,-0.45,0.45,G);
  K.poly([[-1.42,-0.55,-0.15],[-1.12,-0.55,-0.15],[-1.12,-0.55,0.15],[-1.42,-0.55,0.15],[-1.42,-0.55,-0.15]],0.05,0.8,TEAL);
  [[-1.42,-0.15],[-1.12,-0.15],[-1.12,0.15],[-1.42,0.15]].forEach(function(c){K.line([c[0],-0.55,c[1]],[-1.27+(c[0]+1.27)*0.3,-0.25,c[1]*0.3],0.05,0.8,TEAL);});
  K.cylX(-1.3,-0.85,-0.2,0,0.05,{rings:5});
  var A=[-0.85,-0.2,0],B=[0.6,0.2,0],R=0.17,ax=[B[0]-A[0],B[1]-A[1],0],L=Math.hypot(ax[0],ax[1]),ux=ax[0]/L,uy=ax[1]/L;
  function onK(s,a,rr){var c=[A[0]+ax[0]*s,A[1]+ax[1]*s,0];return [c[0]-uy*rr*Math.cos(a),c[1]+ux*rr*Math.cos(a),rr*Math.sin(a)];}
  for(var s=0;s<=1.0001;s+=1/12){var n=24;for(var k=0;k<n;k++)K.add(onK(s,2*PI*k/n,R),0.8,(s>0.55?GOLD:TEAL));}
  [0.22,0.75].forEach(function(s){for(var k=0;k<30;k++)K.add(onK(s,2*PI*k/30,R+0.03),1.1,GOLD);var c=onK(s,PI/2,0);K.line([c[0],c[1]+R+0.03,0],[c[0],G,0],0.06,0.6,DIM);});
  K.box(0.55,0.85,0.0,0.4,-0.2,0.2,0.05,0.8,GOLD);
  K.cylV(0.95,-0.75,-0.45,0,0.13,{rings:3});K.cylV(0.95,-0.45,-0.45,0,0.13,{rings:1,cone:-0.05});K.poly([[-0.85,-0.35,0],[-0.85,-0.88,0],[0.95,-0.88,0],[0.95,-0.75,0]],0.05,0.6,DIM);
  K.cylX(0.75,1.1,0.6,0,0.08,{rings:4});K.cylV(1.32,-0.55,0.3,0,0.14,{dome:true,cone:0.5,legs:G});
  var dust=[[-0.85,-0.35,0],[-0.85,-0.88,0],[0.95,-0.88,0],[0.95,-0.6,0]],prod=[[0.75,0.6,0],[0.7,0.6,0]],silo=[[1.1,0.6,0],[1.2,0.6,0],[1.2,-0.62,0],[1.32,-0.62,0],[1.32,-0.5,0]];
  K.poly(silo,0.05,0.6,DIM);
  var mov=[{n:96,gen:function(t){var o=[];for(var h=0;h<3;h++)for(var j=0;j<32;j++){var s=j/31,a=t*1.6+h*2*PI/3+s*5;o.push(onK(s,a,R).concat([0.95,h===0?LEAF:TEAL]));}return o;}}];
  var feed=[[-1.27,-0.3,0],[-1.27,-0.2,0],[-0.85,-0.2,0]],bed=[[-0.85,-0.2+0.12,0.02],[0.6,0.2+0.12,0.02],[0.7,0.3,0]];
  return plant(r,N,K,mov,[{pts:feed,c:LEAF,w:0.4,sp:0.3},{pts:bed,c:GOLD,w:1.2,sp:0.12},{pts:dust,c:DIM,w:0.4,sp:0.3},{pts:silo,c:LEAF,w:0.5,sp:0.3}],[[-1.27,-0.55,0.15],onK(0.15,PI,R+0.02),onK(0.85,PI,R+0.02),[0.95,-0.6,0.13],[1.32,-0.2,0.14]]);}

function roboLab(r,N){var K=Kit(),T=0.35,G=0.75;
  K.box(-1.4,1.4,T,T+0.05,-0.42,0.42,0.06,0.8,TEAL);[[-1.35,-0.38],[1.35,-0.38],[-1.35,0.38],[1.35,0.38]].forEach(function(c){K.line([c[0],T+0.05,c[1]],[c[0],G,c[1]],0.06,0.6,DIM);});
  K.box(-1.3,-0.8,-0.35,T,-0.25,0.25,0.05,0.85,TEAL);K.ring([-1.05,-0.05,0.25],0.13,"xy",0.04,0.9,GOLD);K.ring([-1.05,-0.05,0.25],0.06,"xy",0.04,0.8,GOLD);
  K.poly([[-1.25,-0.3,0.25],[-0.85,-0.3,0.25],[-0.85,-0.2,0.25],[-1.25,-0.2,0.25],[-1.25,-0.3,0.25]],0.04,0.8,LEAF);
  for(var a=0;a<3;a++)for(var b=0;b<4;b++)K.cylV(-0.65+b*0.07,T-0.12,T,-0.25+a*0.08,0.022,{rings:2,st:0.03,sz:0.7,c:LEAF});
  var px=0.45,pz=0;K.poly([[px,T-0.01,-0.2],[px+0.6,T-0.01,-0.2],[px+0.6,T-0.01,0.2],[px,T-0.01,0.2],[px,T-0.01,-0.2]],0.04,0.8,TEAL);
  for(var i=0;i<12;i++)for(var j=0;j<8;j++)K.add([px+0.04+i*0.0475,T-0.015,-0.17+j*0.0485],0.7,(i+j)%5===0?GOLD:LEAF);
  K.line([0.38,T,-0.3],[0.38,-0.35,-0.3],0.05,0.7,TEAL);K.line([1.12,T,-0.3],[1.12,-0.35,-0.3],0.05,0.7,TEAL);K.line([0.38,-0.35,-0.3],[1.12,-0.35,-0.3],0.05,0.8,TEAL);
  K.line([0.38,T,0.3],[0.38,-0.35,0.3],0.05,0.7,TEAL);K.line([1.12,T,0.3],[1.12,-0.35,0.3],0.05,0.7,TEAL);K.line([0.38,-0.35,0.3],[1.12,-0.35,0.3],0.05,0.8,TEAL);
  K.cylV(-0.2,T-0.08,T,0,0.12,{rings:2,c:GOLD});
  var B=[-0.2,T-0.08,0];
  function arm(t){var th0=0.9*Math.sin(t*0.7),th1=-0.85+0.3*Math.sin(t*0.9),th2=1.1+0.4*Math.sin(t*1.1+1),J1=[B[0],B[1]-0.16,B[2]];
    var d1=[Math.cos(th1)*Math.cos(th0),Math.sin(th1),Math.cos(th1)*Math.sin(th0)],J2=[J1[0]+0.42*d1[0],J1[1]+0.42*d1[1],J1[2]+0.42*d1[2]];
    var a2=th1+th2,d2=[Math.cos(a2)*Math.cos(th0),Math.sin(a2),Math.cos(a2)*Math.sin(th0)],J3=[J2[0]+0.38*d2[0],J2[1]+0.38*d2[1],J2[2]+0.38*d2[2]],J4=[J3[0],J3[1]+0.12,J3[2]];
    var o=[];function seg2(a,b,n,c){for(var k=0;k<=n;k++){var f=k/n;o.push([a[0]+(b[0]-a[0])*f,a[1]+(b[1]-a[1])*f,a[2]+(b[2]-a[2])*f,1.05,c]);}}
    seg2(B,J1,4,TEAL);seg2(J1,J2,12,TEAL);seg2(J2,J3,11,TEAL);seg2(J3,J4,4,GOLD);
    [J1,J2,J3].forEach(function(J){fib(10,0.045,J).forEach(function(p){o.push([p[0],p[1],p[2],0.9,GOLD]);});});
    seg2([J4[0]-0.03,J4[1],J4[2]],[J4[0]-0.03,J4[1]+0.06,J4[2]],2,GOLD);seg2([J4[0]+0.03,J4[1],J4[2]],[J4[0]+0.03,J4[1]+0.06,J4[2]],2,GOLD);return o;}
  var armN=arm(0).length;
  var mov=[{n:armN,gen:arm},{n:30,gen:function(t){var x=0.5+0.5*(0.5+0.5*Math.sin(t*0.6)),o=[];
    for(var k=0;k<10;k++)o.push([x,-0.35,-0.3+k*0.066,0.8,GOLD]);for(var k2=0;k2<10;k2++)o.push([x,-0.35+k2*0.055,0,0.9,GOLD]);
    for(var k3=0;k3<10;k3++)o.push([x-0.05+(k3%5)*0.025,-0.38-(k3>4?0.04:0),0,0.8,TEAL]);return o;}}];
  return plant(r,N,K,mov,[{pts:[[-0.8,-0.2,0.0],[-0.55,-0.2,0.0]],c:LEAF,w:0.3,sp:0.4}],[[-1.05,-0.25,0.25],[0.75,0.31,0.2],[-0.2,0.27,0.12],[-0.55,0.22,-0.1],[1.12,-0.2,0.3]]);}

/* robotic line: packs on a conveyor watched by a camera, one robot takes them apart, a second sorts cells by chemistry into three bins, and cells are opened in a sealed box whose vapours go to a condenser */
function robotLine(r,N){var K=Kit(),G=0.75,BY=0.22;K.floor(-1.45,1.45,-0.45,0.45,G);
  [-0.14,0.14].forEach(function(z){K.line([-1.4,BY,z],[0.3,BY,z],0.05,0.75,TEAL);});
  [-1.3,-0.75,-0.2,0.25].forEach(function(x){K.line([x,BY,-0.14],[x,G,-0.14],0.07,0.5,DIM);K.line([x,BY,0.14],[x,G,0.14],0.07,0.5,DIM);});
  // camera on a post over the conveyor
  K.line([-1.05,-0.45,-0.3],[-1.05,G,-0.3],0.06,0.6,DIM);K.line([-1.05,-0.45,-0.3],[-1.05,-0.45,0],0.05,0.7,DIM);K.box(-1.12,-0.98,-0.45,-0.36,-0.06,0.06,0.03,0.85,TEAL);K.ring([-1.05,-0.33,0],0.035,"xz",0.03,0.8,GOLD);
  // two robot bases
  var B1=[-0.45,0.02,-0.34],B2=[0.55,0.02,-0.3];[B1,B2].forEach(function(B){K.cylV(B[0],B[1],G,B[2],0.08,{rings:3,c:TEAL});});
  // three bins for the cell chemistries
  var bins=[[0.45,LEAF],[0.72,GOLD],[0.99,TEAL]];bins.forEach(function(b){K.box(b[0]-0.11,b[0]+0.11,0.42,G,0.12,0.36,0.04,0.8,b[1]);});
  // sealed opening box with a duct to a condenser
  K.box(1.1,1.44,-0.05,G,-0.3,0.05,0.05,0.85,GOLD);K.box(1.16,1.38,0.15,0.5,-0.22,-0.02,0.05,0.7,TEAL);
  K.line([1.27,-0.05,-0.12],[1.27,-0.45,-0.12],0.04,0.7,DIM);K.cylV(1.27,-0.75,-0.45,-0.12,0.08,{rings:3,c:TEAL});
  var duct=[[1.27,-0.05,-0.12],[1.27,-0.45,-0.12],[1.27,-0.72,-0.12]];
  function arm(t,B,ph,aim){var th0=aim+0.55*Math.sin(t*0.9+ph),th1=-0.7+0.28*Math.sin(t*1.2+ph),th2=1.35+0.35*Math.sin(t*1.4+ph+1),J1=[B[0],B[1]-0.14,B[2]];
    var d1=[Math.cos(th1)*Math.cos(th0),Math.sin(th1),Math.cos(th1)*Math.sin(th0)],J2=[J1[0]+0.36*d1[0],J1[1]+0.36*d1[1],J1[2]+0.36*d1[2]];
    var a2=th1+th2,d2=[Math.cos(a2)*Math.cos(th0),Math.sin(a2),Math.cos(a2)*Math.sin(th0)],J3=[J2[0]+0.34*d2[0],J2[1]+0.34*d2[1],J2[2]+0.34*d2[2]],J4=[J3[0],J3[1]+0.1,J3[2]];
    var o=[];function sg(a,b,n,c){for(var k=0;k<=n;k++){var f=k/n;o.push([a[0]+(b[0]-a[0])*f,a[1]+(b[1]-a[1])*f,a[2]+(b[2]-a[2])*f,1.05,c]);}}
    sg(B,J1,3,TEAL);sg(J1,J2,10,TEAL);sg(J2,J3,9,TEAL);sg(J3,J4,3,GOLD);[J1,J2,J3].forEach(function(J){fib(8,0.04,J).forEach(function(p){o.push([p[0],p[1],p[2],0.9,GOLD]);});});
    sg([J4[0]-0.03,J4[1],J4[2]],[J4[0]-0.03,J4[1]+0.05,J4[2]],2,GOLD);sg([J4[0]+0.03,J4[1],J4[2]],[J4[0]+0.03,J4[1]+0.05,J4[2]],2,GOLD);return o;}
  var aN=arm(0,B1,0,PI/2).length;
  function pack(x,o,c){var w=0.13,h=0.07,d=0.1,y=BY-0.02;[[-w,-d],[w,-d],[w,d],[-w,d]].forEach(function(q,k,A){var n=A[(k+1)%4];for(var i=0;i<4;i++){var f=i/4;o.push([x+q[0]+(n[0]-q[0])*f,y-h,q[1]+(n[1]-q[1])*f,0.9,c]);o.push([x+q[0]+(n[0]-q[0])*f,y,q[1]+(n[1]-q[1])*f,0.9,c]);}});}
  var mov=[{n:aN,gen:function(t){return arm(t,B1,0,PI/2);}},{n:aN,gen:function(t){return arm(t,B2,1.7,PI/2);}},
    {n:4*32,gen:function(t){var o=[];for(var k=0;k<4;k++){var u=(t*0.09+k/4)%1;pack(-1.3+u*1.5,o,u<0.45?GOLD:LEAF);}return o;}},
    {n:3*6,gen:function(t){var o=[];for(var k=0;k<3;k++){var u=(t*0.35+k/3)%1,b=bins[k],a=[0.28,BY-0.05,0],e=[b[0],0.5,0.24],x=a[0]+(e[0]-a[0])*u,y=a[1]+(e[1]-a[1])*u-0.45*Math.sin(PI*u),z=a[2]+(e[2]-a[2])*u;
      for(var j=0;j<6;j++)o.push([x+(j%2)*0.025,y+Math.floor(j/2)*0.025,z,0.9,b[1]]);}return o;}}];
  var P=plant(r,N,K,mov,[{pts:duct,c:LEAF,w:1,sp:0.35,sz:0.8},{pts:[[0.99,0.42,0.24],[1.1,0.42,0.0],[1.2,0.42,-0.1]],c:TEAL,w:0.6,sp:0.25}],[[-1.05,-0.4,0],[-0.45,-0.2,-0.34],[0.55,-0.2,-0.3],[1.27,0.2,-0.12],[1.27,-0.6,-0.12]]);
  P.robot=true;return P;}

function gloveLab(r,N){var K=Kit(),G=0.75;
  K.box(-1.35,-0.2,-0.4,0.3,-0.3,0.3,0.055,0.9,TEAL);
  [-0.98,-0.58].forEach(function(x){K.ring([x,0.0,0.3],0.1,"xy",0.035,1,GOLD);for(var d=1;d<=4;d++)K.ring([x,0.02+d*0.01,0.3-d*0.06],0.085-d*0.006,"xy",0.04,0.75,LEAF);});
  K.cylX(-0.2,0.08,0.12,0,0.11,{rings:4});K.ring([0.08,0.12,0],0.13,"yz",0.04,1,GOLD);
  [[-1.3,-0.25],[-0.25,-0.25],[-1.3,0.25],[-0.25,0.25]].forEach(function(c){K.line([c[0],0.3,c[1]],[c[0],G,c[1]],0.06,0.6,DIM);});
  K.box(0.3,1.0,0.0,0.3,-0.18,0.18,0.05,0.85,TEAL);K.box(0.55,0.75,-0.12,0.0,-0.08,0.08,0.04,0.8,GOLD);
  K.line([0.4,0.3,0],[0.4,G,0],0.06,0.6,DIM);K.line([0.9,0.3,0],[0.9,G,0],0.06,0.6,DIM);
  for(var x=0.15;x<=1.15;x+=0.06)K.ring([x,0.15,0],0.045,"yz",0.035,0.7,TEAL);
  K.ring([0.15,0.15,0],0.08,"yz",0.035,0.9,GOLD);K.ring([1.15,0.15,0],0.08,"yz",0.035,0.9,GOLD);
  [-0.2,0,0.2].forEach(function(z){K.cylV(1.35,-0.45,0.7,z,0.06,{rings:6,dome:true,st:0.045});});
  var gas=[[1.35,-0.55,0],[1.35,-0.62,0],[1.25,-0.62,0],[1.25,0.15,0],[1.15,0.15,0]],gas2=[[1.35,-0.62,0],[-0.78,-0.62,0],[-0.78,-0.4,0]];
  K.poly(gas,0.05,0.6,DIM);K.poly(gas2,0.05,0.6,DIM);
  var mov=[{n:60,gen:function(t){var o=[];for(var k=0;k<5;k++){var x=0.45+k*0.1;for(var j=0;j<12;j++){var a=2*PI*j/12;o.push([x,0.15+0.06*Math.cos(a),0.06*Math.sin(a),0.8+0.5*(0.5+0.5*Math.sin(t*3+k)),GOLD]);}}return o;}}];
  return plant(r,N,K,mov,[{pts:gas,c:LEAF,w:0.6,sp:0.35},{pts:gas2,c:LEAF,w:0.8,sp:0.25},{pts:[[1.15,0.15,0],[0.15,0.15,0]],c:GOLD,w:0.5,sp:0.2}],[[-0.75,-0.4,0.3],[0.0,0.01,0.0],[0.65,0.0,0.18],[1.15,0.07,0.0],[1.35,-0.3,0.2]]);}

/* LFP direct recycling at three scales: a lab bench, a pilot skid and a full plant */
function lfpLab(r,N){var K=Kit(),T=0.35,G=0.75;
  K.box(-1.4,1.4,T,T+0.05,-0.4,0.4,0.06,0.8,TEAL);[[-1.35,-0.36],[1.35,-0.36],[-1.35,0.36],[1.35,0.36]].forEach(function(c){K.line([c[0],T+0.05,c[1]],[c[0],G,c[1]],0.06,0.6,DIM);});
  // hydrothermal relithiation: an autoclave on a hotplate, with a pressure gauge
  K.box(-1.25,-0.85,T-0.06,T,-0.18,0.18,0.05,0.8,GOLD);
  K.cylV(-1.05,-0.2,T-0.06,0,0.12,{rings:4});K.cylV(-1.05,-0.15,T-0.1,0,0.075,{rings:3,st:0.045,sz:0.7,c:LEAF});
  K.ring([-1.05,-0.2,0],0.15,"xz",0.04,0.9,GOLD);K.line([-1.05,-0.2,0],[-1.05,-0.37,0],0.04,0.7,DIM);
  K.ring([-1.05,-0.45,0],0.075,"xy",0.03,0.9,GOLD);
  // annealing: a tube furnace with a quartz tube under flowing gas
  K.box(-0.68,-0.22,-0.08,T,-0.15,0.15,0.05,0.85,TEAL);
  K.cylX(-0.86,-0.04,0.12,0,0.045,{rings:8,st:0.045,sz:0.7,c:LEAF});K.ring([-0.86,0.12,0],0.065,"yz",0.035,0.9,GOLD);K.ring([-0.04,0.12,0],0.065,"yz",0.035,0.9,GOLD);
  // X-ray diffraction: an enclosure, a goniometer circle and a sample stage
  K.box(0.02,0.62,-0.5,T,-0.22,0.22,0.06,0.7,DIM);K.ring([0.32,0.02,0],0.2,"xy",0.035,0.8,GOLD);K.box(0.28,0.36,0.03,0.07,-0.05,0.05,0.03,0.8,LEAF);
  K.line([0.32,0.07,0],[0.32,T,0],0.05,0.7,DIM);
  // cell testing: a battery cycler with coin cells cabled to it
  K.box(0.8,1.35,-0.26,T,-0.2,0.2,0.05,0.85,TEAL);K.poly([[0.86,-0.2,0.2],[1.29,-0.2,0.2],[1.29,0.1,0.2],[0.86,0.1,0.2],[0.86,-0.2,0.2]],0.04,0.6,LEAF);
  var cx=[0.88,0.99,1.1,1.21];cx.forEach(function(x){K.ring([x,T-0.012,0.31],0.035,"xz",0.025,0.8,GOLD);K.line([x,T-0.02,0.28],[x,0.12,0.2],0.05,0.5,DIM);});
  var mov=[
    {n:5,gen:function(t){var c=[-1.05,-0.45,0.01],a=-PI*0.85+PI*0.7*(0.5+0.5*Math.sin(t*0.5)),o=[];for(var k=0;k<5;k++){var rr=0.012*k;o.push([c[0]+rr*Math.cos(a),c[1]+rr*Math.sin(a),c[2],0.9,TEAL]);}return o;}},
    {n:32,gen:function(t){var o=[];for(var k=0;k<4;k++){var x=-0.62+k*0.12,s=0.6+0.4*(0.5+0.5*Math.sin(t*2.6+k*1.3));for(var j=0;j<8;j++){var a=2*PI*j/8;o.push([x,0.12+0.03*Math.cos(a),0.03*Math.sin(a),s,GOLD]);}}return o;}},
    {n:36,gen:function(t){var C=[0.32,0.02,0],th=0.25+0.45*(0.5+0.5*Math.sin(t*0.55)),L=0.17,S=[C[0]-L*Math.cos(th),C[1]-L*Math.sin(th),0],D2=[C[0]+L*Math.cos(th),C[1]-L*Math.sin(th),0],o=[],k;
      for(k=0;k<8;k++){var f=(k+1)/9;o.push([C[0]+(S[0]-C[0])*f,C[1]+(S[1]-C[1])*f,0,0.8,TEAL]);o.push([C[0]+(D2[0]-C[0])*f,C[1]+(D2[1]-C[1])*f,0,0.8,TEAL]);}
      fib(6,0.03,S).forEach(function(p){o.push([p[0],p[1],p[2],1,GOLD]);});fib(6,0.03,D2).forEach(function(p){o.push([p[0],p[1],p[2],1,TEAL]);});
      for(k=0;k<4;k++){var g=(t*1.2+k/4)%1;o.push([S[0]+(C[0]-S[0])*g,S[1]+(C[1]-S[1])*g,0,0.7,GOLD]);o.push([C[0]+(D2[0]-C[0])*g,C[1]+(D2[1]-C[1])*g,0,0.7,GOLD]);}return o;}},
    {n:8,gen:function(t){var o=[];for(var k=0;k<8;k++){var x=0.92+(k%4)*0.11,y=-0.12+(k>3?0.13:0),ph=(t*0.35+k*0.13)%1;o.push([x,y,0.205,0.7+0.6*(0.5+0.5*Math.sin(t*3+k)),ph<0.5?GOLD:LEAF]);}return o;}}];
  var gas=[[-0.86,0.12,0],[-0.04,0.12,0]];K.flowMax=30;
  return plant(r,N,K,mov,[{pts:gas,c:LEAF,w:1,sp:0.25,sz:0.7}],[[-1.05,-0.45,0.09],[-0.45,-0.08,0.15],[0.32,-0.5,0.22],[1.07,-0.26,0.2]]);}

function lfpPilot(r,N){var K=Kit(),G=0.75,B=0.6;
  K.box(-1.42,1.42,B,B+0.06,-0.34,0.34,0.07,0.7,DIM);
  // lithium solution feed tank and dosing pump
  K.cylV(-1.15,-0.35,0.42,0,0.15,{dome:true,legs:B});K.box(-0.92,-0.78,0.44,B,-0.06,0.06,0.04,0.8,GOLD);
  // jacketed, stirred relithiation reactor
  K.cylV(-0.45,-0.3,0.32,0,0.19,{dome:true,cone:0.48,legs:B});[-0.15,0.05,0.25].forEach(function(y){K.ring([-0.45,y,0],0.215,"xz",0.045,0.8,GOLD);});
  K.box(-0.52,-0.38,-0.62,-0.45,-0.06,0.06,0.04,0.85,GOLD);K.line([-0.45,-0.45,0],[-0.45,0.26,0],0.04,0.7,GOLD);
  // filter press
  for(var i=0;i<8;i++)K.rectYZ(-0.02+i*0.04,0.1,0.44,-0.13,0.13,0.06,0.75,TEAL);
  K.line([-0.06,0.07,-0.15],[0.32,0.07,-0.15],0.05,0.7,GOLD);K.line([-0.06,0.07,0.15],[0.32,0.07,0.15],0.05,0.7,GOLD);K.line([-0.04,0.44,0],[-0.04,B,0],0.07,0.5,DIM);K.line([0.3,0.44,0],[0.3,B,0],0.07,0.5,DIM);
  // drum dryer
  K.cylX(0.42,0.82,0.12,0,0.12,{rings:5});K.line([0.48,0.24,0],[0.48,B,0],0.07,0.5,DIM);K.line([0.76,0.24,0],[0.76,B,0],0.07,0.5,DIM);
  // annealing kiln with saggers on shelves
  K.box(0.95,1.38,-0.28,0.45,-0.2,0.2,0.05,0.85,TEAL);[-0.15,0.1,0.33].forEach(function(y){K.line([0.99,y,0],[1.34,y,0],0.05,0.7,GOLD);});
  K.box(1.02,1.31,0.25,0.33,-0.12,0.12,0.04,0.8,LEAF);K.box(1.02,1.31,0.02,0.1,-0.12,0.12,0.04,0.8,LEAF);
  var p1=[[-1.15,0.45,0.05],[-1.15,0.52,0.05],[-0.92,0.52,0.05]],p1b=[[-0.78,0.52,0.05],[-0.7,0.52,0.05],[-0.7,-0.52,0.05],[-0.55,-0.52,0.05],[-0.55,-0.4,0.05]],
      p2=[[-0.45,0.48,0],[-0.45,0.55,0],[-0.08,0.55,0],[-0.08,0.3,0]],p3=[[0.32,0.3,0.05],[0.36,0.3,0.05],[0.36,-0.05,0.05],[0.44,-0.05,0.05]],
      p4=[[0.82,0.12,0],[0.89,0.12,0],[0.89,0.06,0],[0.95,0.06,0]];
  [p1,p1b,p2,p3,p4].forEach(function(p){K.poly(p,0.05,0.6,DIM);});
  var mov=[{n:24,gen:function(t){var o=[];[-0.05,0.2].forEach(function(y,k){for(var b=0;b<2;b++)for(var j=1;j<=6;j++){var a=t*3.2+b*PI+k,rr=j*0.025;o.push([-0.45+rr*Math.cos(a),y,rr*Math.sin(a),0.9,GOLD]);}});return o;}},
    {n:12,gen:function(t){var o=[];for(var j=0;j<12;j++){var a=t*1.4+2*PI*j/12,rr=0.07+0.02*(j%2);o.push([0.5+j*0.025,0.12+rr*Math.cos(a),rr*Math.sin(a),0.85,LEAF]);}return o;}},
    {n:24,gen:function(t){var o=[];[-0.15,0.1,0.33].forEach(function(y,k){for(var j=0;j<8;j++)o.push([1.0+j*0.047,y,0.02,0.7+0.6*(0.5+0.5*Math.sin(t*2.4+k*1.7+j*0.4)),GOLD]);});return o;}}];
  return plant(r,N,K,mov,[{pts:p1.concat(p1b),c:GOLD,w:0.9,sp:0.25},{pts:p2,c:LEAF,w:0.7,sp:0.3},{pts:p3,c:LEAF,w:0.4,sp:0.3},{pts:p4,c:LEAF,w:0.3,sp:0.35}],
    [[-1.15,-0.1,0.15],[-0.45,-0.05,0.215],[0.12,0.07,0.15],[0.62,0.0,0.12],[1.16,-0.28,0.2]]);}

function lfpPlant(r,N){var K=Kit(),G=0.75;K.poly([[-1.45,G,-0.45],[1.45,G,-0.45],[1.45,G,0.45],[-1.45,G,0.45],[-1.45,G,-0.45]],0.09,0.55,DIM);
  // used packs on discharge racks
  K.box(-1.42,-1.04,-0.1,G,-0.2,0.2,0.07,0.6,DIM);[0.2,0.47].forEach(function(y){K.line([-1.42,y,-0.2],[-1.04,y,-0.2],0.07,0.5,DIM);K.line([-1.42,y,0.2],[-1.04,y,0.2],0.07,0.5,DIM);});
  [[0.2,-1.4],[0.2,-1.22],[0.47,-1.4],[0.47,-1.22],[G,-1.4],[G,-1.22]].forEach(function(b){K.box(b[1],b[1]+0.15,b[0]-0.13,b[0]-0.01,-0.13,0.13,0.05,0.8,TEAL);});
  K.box(-1.38,-1.08,-0.26,-0.1,-0.1,0.1,0.04,0.8,GOLD);
  // dismantling conveyor and a robot arm
  [-0.08,0.08].forEach(function(z){K.line([-1.0,0.35,z],[-0.6,0.35,z],0.05,0.7,TEAL);});K.line([-0.95,0.35,0],[-0.95,G,0],0.07,0.5,DIM);K.line([-0.65,0.35,0],[-0.65,G,0],0.07,0.5,DIM);
  var a0=[-0.8,G,-0.26],a1=[-0.8,0.02,-0.26],a2=[-0.7,-0.2,-0.14],a3=[-0.78,0.14,0];K.cylV(-0.8,0.66,G,-0.26,0.05,{rings:1});K.poly([[a0[0],0.66,a0[2]],a1,a2,a3],0.035,0.9,TEAL);K.line(a3,[a3[0],a3[1]+0.06,a3[2]],0.03,0.9,GOLD);[a1,a2,a3].forEach(function(J){K.sphere(J,0.035,8,0.9,TEAL);});
  // cathode separation tank
  K.cylV(-0.4,-0.15,0.32,0,0.12,{cone:0.5,legs:G});K.box(-0.45,-0.35,-0.28,-0.15,-0.05,0.05,0.04,0.8,GOLD);K.line([-0.4,-0.15,0],[-0.4,0.22,0],0.04,0.7,GOLD);
  // bank of relithiation reactors
  var RX=[-0.05,0.18,0.41];RX.forEach(function(x){K.cylV(x,-0.22,0.28,0,0.09,{dome:true,cone:0.42,legs:G});K.ring([x,0.05,0],0.105,"xz",0.045,0.8,GOLD);K.box(x-0.03,x+0.03,-0.36,-0.27,-0.03,0.03,0.04,0.85,GOLD);K.line([x,-0.27,0],[x,0.2,0],0.04,0.6,GOLD);
    K.line([x+0.05,-0.42,0.02],[x+0.05,-0.25,0.02],0.05,0.6,DIM);});
  // belt filter and dryer, roller-hearth kiln, product silo
  K.box(0.52,0.76,0.3,0.5,-0.14,0.14,0.05,0.85,TEAL);K.line([0.54,0.36,0],[0.74,0.36,0],0.04,0.7,GOLD);K.line([0.55,0.5,0],[0.55,G,0],0.07,0.5,DIM);K.line([0.73,0.5,0],[0.73,G,0],0.07,0.5,DIM);
  K.box(0.82,1.2,0.08,0.42,-0.17,0.17,0.05,0.85,TEAL);K.line([0.84,0.14,0],[1.18,0.14,0],0.05,0.7,GOLD);for(var x=0.85;x<1.19;x+=0.06)K.line([x,0.37,-0.15],[x,0.37,0.15],0.06,0.45,DIM);
  K.line([0.86,0.42,0],[0.86,G,0],0.07,0.5,DIM);K.line([1.16,0.42,0],[1.16,G,0],0.07,0.5,DIM);
  K.cylV(1.38,-0.3,0.12,0,0.07,{dome:true,cone:0.3,legs:G});
  var slur=[[-0.6,0.33,0],[-0.56,0.33,0],[-0.56,-0.3,0],[-0.43,-0.3,0],[-0.43,-0.17,0]],hdr=[[-0.4,0.5,0.04],[-0.4,0.6,0.04],[-0.26,0.6,0.04],[-0.26,-0.42,0.04],[0.46,-0.42,0.04]],
      li=[[-0.21,G,-0.08],[-0.21,-0.5,-0.08],[0.46,-0.5,-0.08]],col=[[-0.05,0.42,0],[-0.05,0.56,0],[0.52,0.56,0],[0.52,0.45,0]],chute=[[0.76,0.36,0],[0.82,0.3,0]],
      silo=[[1.2,0.3,0],[1.27,0.3,0],[1.27,-0.45,0],[1.38,-0.45,0],[1.38,-0.36,0]],belt=[[-1.0,0.33,0],[-0.6,0.33,0]];
  [slur,hdr,li,col,chute,silo].forEach(function(p){K.poly(p,0.05,0.6,DIM);});[0.18,0.41].forEach(function(x){K.line([x,0.42,0],[x,0.56,0],0.05,0.6,DIM);});
  var mov=[{n:36,gen:function(t){var o=[];RX.forEach(function(x,k){for(var b=0;b<2;b++)for(var j=1;j<=6;j++){var a=t*3.2+b*PI+k*1.1,rr=j*0.012;o.push([x+rr*Math.cos(a),0.2,rr*Math.sin(a),0.85,GOLD]);}});return o;}},
    {n:12,gen:function(t){var o=[];for(var b=0;b<2;b++)for(var j=1;j<=6;j++){var a=t*2.6+b*PI,rr=j*0.016;o.push([-0.4+rr*Math.cos(a),0.22,rr*Math.sin(a),0.85,GOLD]);}return o;}},
    {n:30,gen:function(t){var o=[];for(var k=0;k<3;k++){var x=0.84+((t*0.05+k/3)%1)*0.3;for(var j=0;j<10;j++)o.push([x+(j%5)*0.012,0.34-(j>4?0.025:0),-0.06+0.03*(j%5)*0+((j%5)-2)*0.025,0.9,LEAF]);}return o;}}];
  return plant(r,N,K,mov,[{pts:belt,c:TEAL,w:0.6,sp:0.1,sz:1.2},{pts:slur,c:LEAF,w:0.5,sp:0.3},{pts:hdr,c:LEAF,w:0.8,sp:0.25},{pts:li,c:GOLD,w:0.8,sp:0.25},{pts:col,c:LEAF,w:0.6,sp:0.25},{pts:silo,c:LEAF,w:0.5,sp:0.3}],
    [[-1.23,-0.1,0.2],[-0.4,0.0,0.13],[0.18,0.0,0.1],[0.64,0.3,0.15],[1.01,0.08,0.18]]);}

/* green hydrogen catalysts: a catalyst surface, a lab cell, an electrolyser stack and a renewable hydrogen plant */
function catSurface(r,N,improved){var a=0.25,st=[],sites=[],i,j;
  for(i=-4;i<=4;i++)for(j=-2;j<=3;j++){var x=i*a+(j%2?a/2:0),z=(j-0.5)*a*0.866;st.push({c:[x,0.14,z+a*0.289],k:1});}
  var top=[];for(i=-4;i<=4;i++)for(j=-2;j<=3;j++){var x2=i*a+(j%2?a/2:0),z2=(j-0.5)*a*0.866;top.push([x2,0,z2]);}
  var siteIdx=[13,40,25,7,47,31,19,52,36];// spread over the surface; the first three are active before improvement
  var nAct=improved?9:3,act={};for(i=0;i<nAct;i++)act[siteIdx[i]]=1;
  var pts=[];st.forEach(function(s){fib(4,0.045,s.c).forEach(function(p){pts.push([p[0],p[1],p[2],0.7,DIM]);});});
  top.forEach(function(c,k){var on=act[k];fib(6,0.06,c).forEach(function(p){pts.push([p[0],p[1],p[2],on?1.05:0.85,on?GOLD:TEAL]);});
    if(on)fib(3,0.02,[c[0],-0.09,c[2]]).forEach(function(p){pts.push([p[0],p[1],p[2],0.6,CREAM]);});});
  var segs=[];top.forEach(function(c,k){top.forEach(function(d,m){if(m>k&&Math.hypot(c[0]-d[0],c[2]-d[2])<a*1.05)segs.push([c,d]);});});
  var S=pts.length,BUB=3,PER=6,B=siteIdx.length*BUB*PER;
  return {kind:"pol",pol:improved?1:0.25,leads:[[1.15,0.05,0]],segs:segs,la:0.35,fn:function(i,t){
    if(i<S)return pts[i];var q=i-S;if(q>=B)return pts[(q*7)%S];
    var s=Math.floor(q/(BUB*PER)),b=Math.floor(q/PER)%BUB,p=q%PER,c=top[siteIdx[s]];
    if(!act[siteIdx[s]])return [c[0],c[1],c[2],0.6,TEAL];
    var u=(t*0.22+b/BUB+s*0.137)%1,rr=0.018+0.05*u,y=-0.12-0.85*u,ang=2*PI*p/PER+t*0.5;
    return [c[0]+rr*Math.cos(ang)+0.04*Math.sin(u*6+s),y,c[2]+rr*Math.sin(ang),0.75,LEAF];}};}

function h2Lab(r,N){var K=Kit(),T=0.35,G=0.75;
  K.box(-1.4,1.4,T,T+0.05,-0.4,0.4,0.06,0.8,TEAL);[[-1.35,-0.36],[1.35,-0.36],[-1.35,0.36],[1.35,0.36]].forEach(function(c){K.line([c[0],T+0.05,c[1]],[c[0],G,c[1]],0.06,0.6,DIM);});
  // lye reservoir and a small pump
  K.cylV(-1.15,-0.2,T,0,0.12,{dome:true,rings:4});K.box(-0.95,-0.82,T-0.1,T,-0.06,0.06,0.04,0.8,GOLD);
  // the lab cell: two end plates, a separator between them, tie rods
  [-0.62,-0.3].forEach(function(x){K.rectYZ(x,-0.22,T-0.01,-0.17,0.17,0.05,0.9,GOLD);});K.rectYZ(-0.46,-0.18,T-0.04,-0.13,0.13,0.05,0.8,LEAF);
  [-0.38,-0.54].forEach(function(x){K.rectYZ(x,-0.18,T-0.04,-0.13,0.13,0.05,0.7,TEAL);});
  [[-0.2,-0.15],[-0.2,0.15],[0.3,-0.15],[0.3,0.15]].forEach(function(c){K.line([-0.66,c[0],c[1]],[-0.26,c[0],c[1]],0.05,0.6,DIM);});
  // potentiostat with a screen
  K.box(-0.05,0.4,-0.18,T,-0.18,0.18,0.05,0.85,TEAL);K.poly([[0.0,-0.13,0.18],[0.35,-0.13,0.18],[0.35,0.1,0.18],[0.0,0.1,0.18],[0.0,-0.13,0.18]],0.04,0.6,LEAF);
  K.line([-0.62,-0.22,0],[-0.62,-0.3,0],0.04,0.7,GOLD);K.poly([[-0.62,-0.3,0],[0.05,-0.3,0],[0.05,-0.18,0]],0.05,0.6,GOLD);
  K.line([-0.3,-0.22,0.05],[-0.3,-0.26,0.05],0.04,0.7,TEAL);K.poly([[-0.3,-0.26,0.05],[0.25,-0.26,0.05],[0.25,-0.18,0.05]],0.05,0.6,TEAL);
  // gas collection: two upturned cylinders in a trough, hydrogen on the left, oxygen on the right
  K.box(0.6,1.3,T-0.1,T,-0.15,0.15,0.04,0.8,TEAL);[0.78,1.12].forEach(function(x){K.cylV(x,-0.55,T-0.03,0,0.065,{rings:6,st:0.045,sz:0.75,c:LEAF});});
  var hTube=[[-0.5,-0.18,-0.08],[-0.5,-0.42,-0.08],[0.5,-0.42,-0.08],[0.5,T-0.05,-0.08],[0.78,T-0.05,-0.02]],oTube=[[-0.42,-0.18,0.08],[-0.42,-0.36,0.08],[0.55,-0.36,0.08],[0.55,T-0.06,0.08],[1.12,T-0.06,0.02]],
      lye=[[-1.15,T-0.02,0.08],[-0.95,T-0.02,0.08],[-0.82,T-0.02,0.08],[-0.62,T-0.02,0.08]];
  [hTube,oTube,lye].forEach(function(p){K.poly(p,0.05,0.55,DIM);});
  var mov=[{n:24,gen:function(t){var f=(t*0.08)%1,o=[],k;// hydrogen collects twice as fast as oxygen
      for(k=0;k<12;k++){var a=2*PI*k/12;o.push([0.78+0.06*Math.cos(a),-0.5+0.75*f,0.06*Math.sin(a),0.9,LEAF]);}
      for(k=0;k<12;k++){var b=2*PI*k/12;o.push([1.12+0.06*Math.cos(b),-0.5+0.375*f,0.06*Math.sin(b),0.9,GOLD]);}return o;}},
    {n:14,gen:function(t){var o=[],d=0.5+0.5*Math.sin(t*0.3);for(var k=0;k<14;k++){var x=k/13,v=0.25+0.25*Math.log(1+12*x)/Math.log(13)+0.35*x-0.12*d*(0.6+x);o.push([0.03+0.29*x,0.08-0.2*v,0.185,0.75,GOLD]);}return o;}}];
  K.flowMax=60;
  return plant(r,N,K,mov,[{pts:hTube,c:LEAF,w:1,sp:0.22,sz:0.8},{pts:oTube,c:GOLD,w:0.5,sp:0.18,sz:0.8},{pts:lye,c:TEAL,w:0.4,sp:0.2,sz:0.7}],
    [[-1.15,-0.1,0.12],[-0.46,-0.22,0.17],[0.18,-0.18,0.18],[0.95,-0.4,0.07]]);}

function h2Stack(r,N){var K=Kit(),G=0.75,B=0.6;
  K.box(-1.42,1.42,B,B+0.06,-0.34,0.34,0.07,0.7,DIM);
  // rectifier cabinet
  K.box(-1.38,-1.0,-0.45,B,-0.2,0.2,0.05,0.85,TEAL);[-0.3,-0.15,0.0].forEach(function(y){K.line([-1.32,y,0.2],[-1.06,y,0.2],0.05,0.6,GOLD);});
  // electrolyser stack: end plates, cells and tie rods
  [-0.65,0.05].forEach(function(x){K.rectYZ(x,-0.32,0.45,-0.26,0.26,0.05,0.95,GOLD);});
  for(var i=1;i<14;i++)K.rectYZ(-0.65+i*0.05,-0.27,0.4,-0.22,0.22,0.06,0.7,i%2?TEAL:LEAF);
  [[-0.29,-0.22],[-0.29,0.22],[0.42,-0.22],[0.42,0.22]].forEach(function(c){K.line([-0.7,c[0],c[1]],[0.1,c[0],c[1]],0.05,0.6,DIM);});
  [[-0.65,0.45],[0.05,0.45]].forEach(function(c){K.line([c[0],c[1],0],[c[0],B,0],0.07,0.5,DIM);});
  // hydrogen and oxygen separators, lye cooler and pump
  [0.38,0.7].forEach(function(x){K.cylV(x,-0.5,0.25,0,0.11,{dome:true,legs:B});});
  K.cylX(0.95,1.35,0.38,0,0.07,{rings:5});K.box(1.0,1.14,0.48,B,-0.06,0.06,0.04,0.8,GOLD);
  var bus=[[-1.0,-0.3,0],[-0.8,-0.3,0],[-0.8,-0.38,0],[-0.65,-0.38,0]],bus2=[[-1.0,-0.15,0.12],[-0.72,-0.15,0.12],[-0.72,-0.42,0.12],[0.05,-0.42,0.12],[0.05,-0.32,0.12]],
      h=[[-0.45,-0.32,-0.1],[-0.45,-0.62,-0.1],[0.38,-0.62,-0.1],[0.38,-0.56,-0.1]],o=[[-0.15,-0.32,0.1],[-0.15,-0.68,0.1],[0.7,-0.68,0.1],[0.7,-0.56,0.1]],
      hout=[[0.38,-0.6,0],[0.38,-0.75,0],[1.4,-0.75,0]],lye=[[0.38,0.25,0.05],[0.38,0.38,0.05],[0.95,0.38,0.05]],lye2=[[1.35,0.38,0],[1.4,0.38,0],[1.4,0.52,0],[-0.3,0.52,0],[-0.3,0.42,0]];
  [bus,bus2,h,o,hout,lye,lye2].forEach(function(p){K.poly(p,0.05,0.55,DIM);});K.line([0.7,0.25,0.05],[0.7,0.38,0.05],0.05,0.55,DIM);
  var mov=[{n:28,gen:function(t){var o2=[];for(var c=0;c<14;c++){var x=-0.625+c*0.05;for(var j=0;j<2;j++){var u=(t*0.35+c*0.17+j*0.5)%1;o2.push([x,0.35-0.65*u,(j?0.1:-0.1),0.6+0.3*Math.sin(u*PI),j?GOLD:LEAF]);}}return o2;}}];
  return plant(r,N,K,mov,[{pts:bus.concat([[-0.65,-0.38,0]]),c:GOLD,w:0.5,sp:0.4,sz:0.7},{pts:h,c:LEAF,w:0.8,sp:0.25},{pts:o,c:GOLD,w:0.5,sp:0.25},{pts:hout,c:LEAF,w:0.6,sp:0.3},{pts:lye.concat(lye2),c:TEAL,w:0.9,sp:0.15,sz:0.7}],
    [[-1.19,-0.45,0.2],[-0.3,-0.32,0.26],[0.38,-0.3,0.11],[0.7,-0.3,0.11],[1.15,0.31,0.07]]);}

function h2Farm(r,N){var K=Kit(),G=0.75;K.poly([[-1.45,G,-0.45],[1.45,G,-0.45],[1.45,G,0.45],[-1.45,G,0.45],[-1.45,G,-0.45]],0.09,0.55,DIM);
  // solar rows
  [-0.3,0.0,0.3].forEach(function(z){K.poly([[-1.42,0.62,z-0.1],[-1.08,0.62,z-0.1],[-1.08,0.48,z+0.06],[-1.42,0.48,z+0.06],[-1.42,0.62,z-0.1]],0.05,0.75,TEAL);
    [-1.31,-1.2].forEach(function(x){K.line([x,0.62,z-0.1],[x,0.48,z+0.06],0.05,0.5,TEAL);});K.line([-1.25,0.56,z],[-1.25,G,z],0.07,0.45,DIM);});
  // wind turbine
  var hub=[-0.85,-0.72,0];K.line([-0.85,G,0],[-0.85,-0.68,0],0.06,0.7,DIM);K.box(-0.89,-0.77,-0.76,-0.68,-0.04,0.04,0.03,0.85,TEAL);
  // rectifier, two stacks, separators, dryer, compressor and storage
  K.box(-0.62,-0.42,0.2,G,-0.16,0.16,0.05,0.85,TEAL);
  [-0.15,0.15].forEach(function(z){[-0.32,0.08].forEach(function(x){K.rectYZ(x,0.22,0.6,z-0.11,z+0.11,0.05,0.85,GOLD);});for(var i=1;i<8;i++)K.rectYZ(-0.32+i*0.05,0.25,0.57,z-0.09,z+0.09,0.07,0.6,TEAL);K.line([-0.12,0.6,z],[-0.12,G,z],0.07,0.45,DIM);});
  [0.3,0.48].forEach(function(x){K.cylV(x,-0.2,0.35,0,0.075,{dome:true,legs:G});});
  [0.68,0.8].forEach(function(x){K.cylV(x,-0.05,0.45,0,0.05,{dome:true,legs:G,st:0.045});});
  K.box(0.92,1.1,0.3,G,-0.14,0.14,0.05,0.85,GOLD);K.cylX(0.94,1.08,0.22,0,0.06,{rings:3});
  [0.2,0.48].forEach(function(y){K.cylX(1.18,1.43,y,0,0.09,{rings:5});K.line([1.22,y+0.09,0],[1.22,G,0],0.07,0.45,DIM);K.line([1.4,y+0.09,0],[1.4,G,0],0.07,0.45,DIM);});
  var sun=[[-1.08,0.55,0],[-0.95,0.55,0],[-0.95,0.4,0],[-0.62,0.4,0]],wind=[[-0.85,-0.68,0],[-0.85,0.3,0.02],[-0.62,0.3,0.02]],dc=[[-0.42,0.4,0],[-0.32,0.4,0]],
      h=[[-0.12,0.22,-0.15],[-0.12,-0.32,-0.15],[0.3,-0.32,-0.15],[0.3,-0.25,-0.15]],o=[[-0.12,0.22,0.15],[-0.12,-0.38,0.15],[0.48,-0.38,0.15],[0.48,-0.25,0.15]],o2=[[0.48,-0.3,0.05],[0.48,-0.55,0.05]],
      dry=[[0.3,0.35,0],[0.3,0.5,0],[0.68,0.5,0],[0.68,0.45,0]],comp=[[0.8,-0.08,0],[0.8,-0.2,0],[1.0,-0.2,0],[1.0,0.16,0]],sto=[[1.1,0.45,0],[1.16,0.45,0],[1.16,0.3,0],[1.18,0.3,0]];
  [sun,wind,dc,h,o,o2,dry,comp,sto].forEach(function(p){K.poly(p,0.05,0.55,DIM);});
  var mov=[{n:30,gen:function(t){var o3=[];for(var b=0;b<3;b++){var a=t*1.1+b*2*PI/3;for(var j=1;j<=10;j++){var rr=j*0.028;o3.push([hub[0]+rr*Math.cos(a),hub[1]+rr*Math.sin(a),0.06,0.8,TEAL]);}}return o3;}}];
  return plant(r,N,K,mov,[{pts:sun,c:GOLD,w:0.6,sp:0.35,sz:0.7},{pts:wind,c:GOLD,w:0.6,sp:0.3,sz:0.7},{pts:dc,c:GOLD,w:0.3,sp:0.5,sz:0.7},{pts:h,c:LEAF,w:0.7,sp:0.25},{pts:o.concat(o2),c:TEAL,w:0.5,sp:0.25,sz:0.7},{pts:dry.concat(comp).concat(sto),c:LEAF,w:0.9,sp:0.18}],
    [[-0.52,0.2,0.16],[-0.12,0.22,0.26],[0.3,-0.1,0.075],[0.74,0.0,0.05],[1.3,0.11,0.09]]);}

/* fit every shape to the same space, so sizes match */
function fitShape(sh,N,mode,tilt){var P=[],i;if(sh.pts)P=sh.pts;else{for(i=0;i<N;i++)P.push(sh.fn(i,0));for(i=0;i<N;i++)P.push(sh.fn(i,1.7));}
  var mn=[1e9,1e9,1e9],mx=[-1e9,-1e9,-1e9];P.forEach(function(p){for(var k=0;k<3;k++){if(p[k]<mn[k])mn[k]=p[k];if(p[k]>mx[k])mx[k]=p[k];}});
  var c=[(mn[0]+mx[0])/2,(mn[1]+mx[1])/2,(mn[2]+mx[2])/2],ex=0,ey=0,A=mode==="spin"?PI/2:0.3;
  P.forEach(function(p){var x=p[0]-c[0],y=p[1]-c[1],z=p[2]-c[2],rxz=Math.hypot(x,z);
    var w=mode==="spin"?rxz:Math.abs(x)*Math.cos(A)+Math.abs(z)*Math.sin(A);if(w>ex)ex=w;var h=Math.abs(y)*Math.cos(tilt)+(mode==="spin"?rxz:Math.abs(z))*Math.sin(tilt);if(h>ey)ey=h;});
  var k=Math.min(1.36/ex,0.92/ey);function T(p){return [(p[0]-c[0])*k,(p[1]-c[1])*k,(p[2]-c[2])*k,p[3],p[4]];}
  var o={};if(sh.pts)o.pts=sh.pts.map(T);if(sh.fn){var f=sh.fn;o.fn=function(i,t){return T(f(i,t));};}
  if(sh.segs)o.segs=sh.segs.map(function(s){return [T(s[0]),T(s[1])];});if(sh.la)o.la=sh.la;o.kind=sh.kind||"none";if(sh.pol!=null)o.pol=sh.pol;if(sh.sensors)o.sensors=sh.sensors.map(T);if(sh.leads)o.leads=sh.leads.map(T);if(sh.robot)o.robot=true;return o;}


/* ---------- materials from ChakraDhārā's own field ---------- */
function ballStick(atoms,bonds,dbl){var pts=[],segs=[];
  atoms.forEach(function(a){fib(a[4]||12,a[3],[a[0],a[1],a[2]]).forEach(function(p){pts.push([p[0],p[1],p[2],a[3]>0.06?1.05:0.8,a[5]]);});});
  bonds.forEach(function(b){var A=atoms[b[0]],B=atoms[b[1]];segs.push([A.slice(0,3),B.slice(0,3)]);seg(A,B,6).forEach(function(p){pts.push([p[0],p[1],p[2],0.5]);});});
  (dbl||[]).forEach(function(b){var A=atoms[b[0]],B=atoms[b[1]],dx=B[0]-A[0],dy=B[1]-A[1],L=Math.hypot(dx,dy)||1,ox=-dy/L*0.035,oy=dx/L*0.035;
    segs.push([[A[0]+ox,A[1]+oy,A[2]],[B[0]+ox,B[1]+oy,B[2]]]);});
  return {pts:pts,segs:segs,kind:"mat"};}
/* citric acid, a mild organic acid used to leach metals from spent batteries */
function citricAcid(){var C=function(x,y,z){return [x,y,z,0.075,14,TEAL];},O=function(x,y,z){return [x,y,z,0.07,14,GOLD];},H=function(x,y,z){return [x,y,z,0.04,6,LEAF];};
  var A=[C(-0.45,0.1,0),C(0,-0.12,0),C(0.45,0.1,0),C(-0.85,-0.12,0.1),C(0.85,-0.12,-0.1),C(0,-0.6,0.15),
    O(0,0.05,-0.42),H(0.12,0.22,-0.58),
    O(-0.92,-0.52,0.22),O(-1.2,0.08,0.1),H(-1.42,-0.05,0.1),
    O(0.92,-0.52,-0.22),O(1.2,0.08,-0.1),H(1.42,-0.05,-0.1),
    O(-0.3,-0.86,0.3),O(0.3,-0.82,0.05),H(0.38,-1.02,0.05),
    H(-0.52,0.36,0.25),H(-0.52,0.36,-0.25),H(0.52,0.36,0.25),H(0.52,0.36,-0.25)];
  var B=[[0,1],[1,2],[0,3],[2,4],[1,5],[1,6],[6,7],[3,8],[3,9],[9,10],[4,11],[4,12],[12,13],[5,14],[5,15],[15,16],[0,17],[0,18],[2,19],[2,20]];
  return ballStick(A,B,[[3,8],[4,11],[5,14]]);}
/* a metal ion surrounded by six water molecules, as it sits in leach liquor */
function hexaAqua(){var o=octaComplex();o.kind="mat";return o;}
/* LiFePO4 (olivine): FeO6 octahedra and PO4 tetrahedra, with lithium in channels */
function olivine(){var pts=[],segs=[];
  function oct(c,r){var V=[[r,0,0],[-r,0,0],[0,r,0],[0,-r,0],[0,0,r],[0,0,-r]].map(function(d){return [c[0]+d[0],c[1]+d[1],c[2]+d[2]];});
    fib(12,0.05,c).forEach(function(p){pts.push([p[0],p[1],p[2],1,TEAL]);});V.forEach(function(v){fib(4,0.025,v).forEach(function(p){pts.push([p[0],p[1],p[2],0.7,GOLD]);});});
    for(var a=0;a<6;a++)for(var b=a+1;b<6;b++){if(Math.abs((a>>1)-(b>>1))>0||a===b)if((a>>1)!==(b>>1)){segs.push([V[a],V[b]]);seg(V[a],V[b],3).forEach(function(p){pts.push([p[0],p[1],p[2],0.45,TEAL]);});}}}
  function tet(c,r){var s=r/Math.sqrt(3),V=[[s,s,s],[s,-s,-s],[-s,s,-s],[-s,-s,s]].map(function(d){return [c[0]+d[0],c[1]+d[1],c[2]+d[2]];});
    fib(8,0.038,c).forEach(function(p){pts.push([p[0],p[1],p[2],0.95,LEAF]);});V.forEach(function(v){fib(4,0.025,v).forEach(function(p){pts.push([p[0],p[1],p[2],0.7,GOLD]);});});
    for(var a=0;a<4;a++)for(var b=a+1;b<4;b++){segs.push([V[a],V[b]]);seg(V[a],V[b],3).forEach(function(p){pts.push([p[0],p[1],p[2],0.45,LEAF]);});}}
  for(var i=0;i<5;i++)for(var j=0;j<3;j++){var c=[-0.9+i*0.45,-0.45+j*0.45,(i%2?0.2:-0.2)];if((i+j)%2===0)oct(c,0.17);else tet(c,0.17);}
  for(var k=0;k<9;k++)[-0.225,0.225].forEach(function(y){var c=[-0.9+k*0.225,y,0];fib(4,0.025,c).forEach(function(p){pts.push([p[0],p[1],p[2],0.65,CREAM]);});});
  return {pts:pts,segs:segs,kind:"mat"};}
/* graphite with lithium between the layers, the anode of a lithium-ion cell */
function graphiteLi(){var o=layered(),a=0.27;[-0.21,0.21].forEach(function(y){for(var i=-2;i<=2;i++)for(var j=-2;j<=2;j++){var x=i*a*1.5+(j%2?a*0.75:0),z=j*a*Math.sqrt(3)/2*1.5;if(x*x+z*z<0.5)fib(5,0.035,[x,y,z]).forEach(function(p){o.pts.push([p[0],p[1],p[2],0.9,CREAM]);});}});o.kind="mat";return o;}
/* a perovskite oxide (ABO3): corner-sharing BO6 octahedra around A-site ions, used as electrolyser catalysts */
function perovskite(){var pts=[],segs=[],r=0.3,Os={};
  [-0.3,0.3].forEach(function(x){[-0.3,0.3].forEach(function(y){[-0.3,0.3].forEach(function(z){var c=[x,y,z];fib(12,0.055,c).forEach(function(p){pts.push([p[0],p[1],p[2],1,TEAL]);});
    var V=[[r,0,0],[-r,0,0],[0,r,0],[0,-r,0],[0,0,r],[0,0,-r]].map(function(d){return [c[0]+d[0],c[1]+d[1],c[2]+d[2]];});
    V.forEach(function(v){Os[v.map(function(q){return q.toFixed(2);}).join()]=v;});
    for(var a=0;a<6;a++)for(var b=a+1;b<6;b++)if((a>>1)!==(b>>1))segs.push([V[a],V[b]]);});});});
  Object.keys(Os).forEach(function(k){fib(5,0.03,Os[k]).forEach(function(p){pts.push([p[0],p[1],p[2],0.75,GOLD]);});});
  [[0,0,0]].concat([[-0.6,-0.6,-0.6],[0.6,-0.6,-0.6],[-0.6,0.6,-0.6],[0.6,0.6,-0.6],[-0.6,-0.6,0.6],[0.6,-0.6,0.6],[-0.6,0.6,0.6],[0.6,0.6,0.6]]).forEach(function(c){fib(16,0.075,c).forEach(function(p){pts.push([p[0],p[1],p[2],1.1,LEAF]);});});
  segs.forEach(function(s){seg(s[0],s[1],3).forEach(function(p){pts.push([p[0],p[1],p[2],0.4,TEAL]);});});
  return {pts:pts,segs:segs,kind:"mat"};}
/* water splitting on a catalyst surface: water molecules above the surface, hydrogen and oxygen leaving it */
function waterSplit(r,N){var st=[],segs=[],i,j,k;
  function sp(i,j,k){return [-1.05+i*0.3+(k?0.15:0),0.5+k*0.14,-0.5+j*0.25+(k?0.12:0)];}
  for(i=0;i<8;i++)for(j=0;j<5;j++)for(k=0;k<2;k++){var c=sp(i,j,k);fib(6,0.04,c).forEach(function(p){st.push([p[0],p[1],p[2],0.9,(i+j+k)%3===0?GOLD:TEAL]);});
    if(i<7)segs.push([c,sp(i+1,j,k)]);if(j<4)segs.push([c,sp(i,j+1,k)]);if(k===0)segs.push([c,sp(i,j,1)]);}
  var waters=[];for(i=0;i<7;i++){var o=[-0.95+i*0.32,0.18+0.06*Math.sin(i*2.1),-0.3+0.2*Math.cos(i*1.7)],a=i*0.9;
    var h1=[o[0]+0.09*Math.cos(a),o[1]+0.07,o[2]+0.09*Math.sin(a)],h2=[o[0]-0.09*Math.cos(a+0.4),o[1]+0.07,o[2]-0.09*Math.sin(a+0.4)];
    fib(10,0.055,o).forEach(function(p){st.push([p[0],p[1],p[2],1,GOLD]);});[h1,h2].forEach(function(h){fib(4,0.03,h).forEach(function(p){st.push([p[0],p[1],p[2],0.75,LEAF]);});segs.push([o,h]);});}
  var mol=[];for(k=0;k<7;k++)mol.push({h:k%3!==2,x:-0.9+k*0.3+0.1*r(),z:(r()-0.5)*0.7,o:r(),sp:0.12+r()*0.08});
  var M=mol.length*10,S=st.length;
  var fn=function(idx,t){if(idx<S)return st[idx];var m=idx-S;if(m<M){var q=mol[Math.floor(m/10)],u=(t*q.sp+q.o)%1,y=0.38-u*1.25,w=m%10,sd=w<5?-1:1,c=[q.x+0.02*Math.sin(t*2+q.o*9),y,q.z],d=q.h?0.05:0.06;
      var pp=fib(5,q.h?0.028:0.045,[c[0]+sd*d,c[1],c[2]])[w%5];return [pp[0],pp[1],pp[2],q.h?0.8:1,q.h?LEAF:GOLD];}
    return st[(idx*7)%S];};
  return {fn:fn,segs:segs,kind:"mat"};}

/* a protein drawn as a cartoon: two alpha helices, a three-stranded beta sheet, and the loops between them */
function protein(){var pts=[],segs=[],trace=[];
  function add(p,sz,col){pts.push([p[0],p[1],p[2],sz,col]);}
  function helix(a,b,col){var n=90,L=Math.hypot(b[0]-a[0],b[1]-a[1],b[2]-a[2]),turns=L/0.16,o=[];
    for(var i=0;i<=n;i++){var f=i/n,ang=2*PI*turns*f,c=[a[0]+(b[0]-a[0])*f,a[1]+(b[1]-a[1])*f,a[2]+(b[2]-a[2])*f];
      [-0.022,0,0.022].forEach(function(w,k){var p=[c[0]+0.12*Math.cos(ang),c[1]+w,c[2]+0.12*Math.sin(ang)];add(p,k===1?0.9:0.6,col);if(k===1)o.push(p);});}
    return o;}
  function strand(a,b,col){var n=40,o=[];for(var i=0;i<=n;i++){var f=i/n,zig=0.025*Math.sin(f*PI*14),c=[a[0]+(b[0]-a[0])*f+zig,a[1]+(b[1]-a[1])*f,a[2]+(b[2]-a[2])*f];
      var w=f<0.82?0.05:0.1*(1-(f-0.82)/0.18);[-1,-0.5,0,0.5,1].forEach(function(k){add([c[0]+k*w,c[1],c[2]],k===0?0.9:0.65,col);});o.push(c);}return o;}
  function loop(a,b,bulge){var o=[],n=24;for(var i=1;i<n;i++){var f=i/n,s=Math.sin(PI*f),c=[a[0]+(b[0]-a[0])*f+bulge[0]*s,a[1]+(b[1]-a[1])*f+bulge[1]*s,a[2]+(b[2]-a[2])*f+bulge[2]*s];add(c,0.6,LEAF);o.push(c);}return o;}
  var H1=helix([-0.75,-0.5,-0.15],[-0.75,0.45,-0.15],TEAL);
  var L1=loop(H1[H1.length-1],[-0.3,0.48,0.1],[0,0.22,0.1]);
  var S1=strand([-0.3,0.48,0.1],[-0.3,-0.48,0.1],GOLD);
  var L2=loop([-0.3,-0.48,0.1],[-0.05,-0.48,0.14],[0,-0.16,0]);
  var S2=strand([-0.05,-0.48,0.14],[-0.05,0.48,0.14],GOLD);
  var L3=loop([-0.05,0.48,0.14],[0.2,0.48,0.1],[0,0.16,0]);
  var S3=strand([0.2,0.48,0.1],[0.2,-0.48,0.1],GOLD);
  var L4=loop([0.2,-0.48,0.1],[0.65,-0.5,-0.12],[0.1,-0.25,-0.2]);
  var H2=helix([0.65,-0.5,-0.12],[0.65,0.45,-0.12],TEAL);
  trace=H1.concat(L1,S1,L2,S2,L3,S3,L4,H2);for(var i=0;i<trace.length-1;i+=2)segs.push([trace[i],trace[Math.min(trace.length-1,i+2)]]);
  return {pts:pts,segs:segs,kind:"mat"};}

/* 12. large data flowing into one model that forms molecules, crystals, lab setups and plants, faster as the data grows */
D.push({title:"Large data, faster discovery",text:"A torrent of data flows into one model, which forms molecules, crystals, lab setups and plants faster as the data grows.",
  N:900,flow:true,noText:true,accel:true,view:{cx:0.73,w:0.47,d:7,hk:0.72},
  make:function(r,N){
    function S(o){return {pts:sortX(fit(o.pts,N,r)),segs:o.segs,kind:o.kind};}
    var spinA=function(t){return [t*0.4,0.32];},sway=function(t){return [-0.35+Math.sin(t*0.45)*0.28,0.36];};
    var bat=D[8].make(r,N).shapes[0];bat.kind="cell";bat.leads=[[0,-0.76,0],[0.42,0.7,0]];
    var L=[
      ["spin",S(citricAcid()),spinA],
      ["sway",roboLab(r,N),sway],
      ["sway",S(olivine()),function(t){return [0.35+Math.sin(t*0.45)*0.35,0.3];}],
      ["sway",h2Plant(r,N),sway,"h2"],
      ["sway",waterSplit(r,N),function(t){return [-0.3+Math.sin(t*0.4)*0.3,0.42];},"h2"],
      ["sway",recyclePlant(r,N),sway],
      ["spin",S(graphiteLi()),function(t){return [t*0.35,0.38];}],
      ["sway",gloveLab(r,N),sway],
      ["sway",bat,function(t){return [Math.sin(t*0.5)*0.3,0.15];}],
      ["spin",S(hexaAqua()),spinA],
      ["sway",refinery(r,N),sway],
      ["spin",S(perovskite()),function(t){return [t*0.3+0.4,0.4];},"h2"],
      ["sway",kilnLine(r,N),sway],
      ["sway",S(protein()),function(t){return [0.25+Math.sin(t*0.5)*0.55,0.28];}]
    ];
    var hold=[4.6,4.2,4.0,4.2,3.8,4.0,3.6,3.8,2.2,3.4,3.6,3.0,3.4,2.4];
    var noH2=(typeof window!=="undefined"&&window.SITE&&window.SITE.showHydrogen===false);
    if(noH2){hold=hold.filter(function(h,k){return L[k][3]!=="h2";});L=L.filter(function(l){return l[3]!=="h2";});}
    var sh=L.map(function(l){return fitShape(l[1],N,l[0],0.4);}),rots=L.map(function(l){return l[2];});
    var seq=[["s",1.4]];hold.forEach(function(h,k){seq.push([k,h]);});seq.push(["s",1.4]);
    return {shapes:sh,seq:seq,rot:function(t,ph){return rots[ph](t);}};}});

/* data layer -> AI layer -> material or plant -> sensors -> back to data: one feedback loop */
function Flow(d,seed,pal){
  var sim=new Sim(d,seed,pal),r=rng(seed+5),self=this,init=false;
  var L={deckX:0.105,deckW:0.15,aiX0:0.295,aiX1:0.425,top:0.07,rail:0.93};
  var layers=[6,9,11,9,6],W8=[];for(var i=0;i<24;i++)W8.push(0.35+0.65*r());
  var inP=[],fwP=[],rtP=[],nextIn=0,nextFw=0,sensT=[0,0,0,0,0,0];
  // phases advance by speed x frame time, so a faster speed never jumps the phase; all reset when the shapes start over
  var tmr={wave:0,cos:0,ctl:0,lp:0};
  this.state=sim.state;
  function it(){return sim.prog==null?0.25:0.25+0.75*sim.prog;}
  function bez(a,b,c,u){var v=1-u;return [v*v*a[0]+2*v*u*b[0]+u*u*c[0],v*v*a[1]+2*v*u*b[1]+u*u*c[1]];}
  function poly(P,u){var Ls=[0];for(var i=1;i<P.length;i++)Ls.push(Ls[i-1]+Math.hypot(P[i][0]-P[i-1][0],P[i][1]-P[i-1][1]));var d=u*Ls[Ls.length-1],k=1;while(k<P.length-1&&Ls[k]<d)k++;
    var f=(d-Ls[k-1])/Math.max(1e-6,Ls[k]-Ls[k-1]);return [P[k-1][0]+(P[k][0]-P[k-1][0])*f,P[k-1][1]+(P[k][1]-P[k-1][1])*f];}
  function nodes(Wd,H){var o=[];layers.forEach(function(n,c){var x=Wd*(L.aiX0+(L.aiX1-L.aiX0)*c/(layers.length-1));for(var j=0;j<n;j++)o.push({c:c,x:x,y:H*(0.5+(j-(n-1)/2)*0.042)});});return o;}
  var lastT=0;
  this.step=function(t,dt,snap){sim.step(t,dt,snap);var I=it(),k;
    if(snap){tmr.wave=0.3;tmr.cos=0.6;tmr.ctl=8.6;for(k=0;k<6;k++){inP.push({u:k/6,a:r(),b:r()});fwP.push({u:k/6});}return;}
    var lp=sim.prog==null?0:sim.prog;if(lp<tmr.lp-0.5){tmr.wave=0;tmr.cos=0;tmr.ctl=0;sensT=[0,0,0,0,0,0];}tmr.lp=lp;
    tmr.wave+=dt*(0.32+0.55*I);tmr.cos+=dt*(0.8+0.6*I)/5.6;tmr.ctl+=dt*(0.6+0.9*I)/1.15;
    nextIn-=dt;if(nextIn<=0){inP.push({u:0,a:r(),b:r(),ty:(r()*4)|0});nextIn=0.75/(0.6+1.6*I);}
    nextFw-=dt;if(nextFw<=0){fwP.push({u:0});nextFw=0.9/(0.6+1.4*I);}
    inP.forEach(function(p){p.u+=dt/1.6;});fwP.forEach(function(p){p.u+=dt/2.4;});rtP.forEach(function(p){p.u+=dt/3.2;});
    inP=inP.filter(function(p){return p.u<1;});fwP=fwP.filter(function(p){return p.u<1;});rtP=rtP.filter(function(p){return p.u<1;});lastT=t;};
  function card(ctx,x,y,w,h,ty,a,u,seedK){ctx.fillStyle=rgba(CREAM,0.05*a);ctx.strokeStyle=rgba(LINE,0.85*a);ctx.lineWidth=1*u;ctx.beginPath();ctx.rect(x,y,w,h);ctx.fill();ctx.stroke();
    var px=x+0.12*w,pw=0.76*w,k;if(ty===0){for(k=0;k<4;k++){var hv=(Math.sin(seedK*9.1+k*4.7)+1)/2;ctx.fillStyle=rgba(COLS[k%3],0.75*a);ctx.fillRect(px,y+h*(0.18+k*0.18),pw*(0.35+0.6*hv),h*0.09);}}
    else if(ty===1){ctx.strokeStyle=rgba(TEAL,a);ctx.lineWidth=1.3*u;ctx.beginPath();for(k=0;k<=14;k++){var yy=y+h*(0.55-0.3*Math.sin(k*0.8+seedK)*Math.exp(-k*0.04));if(k)ctx.lineTo(px+pw*k/14,yy);else ctx.moveTo(px,yy);}ctx.stroke();}
    else if(ty===2){ctx.strokeStyle=rgba(GOLD,a);ctx.lineWidth=1.2*u;ctx.beginPath();for(k=0;k<=24;k++){var xx=px+pw*k/24,pk=Math.exp(-Math.pow((k-6-seedK%3),2)/2)+0.7*Math.exp(-Math.pow((k-15),2)/1.5)+0.4*Math.exp(-Math.pow((k-20),2)/1);var y2=y+h*(0.82-0.6*pk);if(k)ctx.lineTo(xx,y2);else ctx.moveTo(xx,y2);}ctx.stroke();}
    else{for(var gx=0;gx<6;gx++)for(var gy=0;gy<4;gy++){var v=(Math.sin(seedK*3.3+gx*1.7+gy*2.9)+1)/2;ctx.fillStyle=rgba(LEAF,(0.15+0.7*v)*a);ctx.fillRect(px+gx*pw/6,y+h*0.15+gy*h*0.18,pw/6-1*u,h*0.16);}}}
  function arrow(ctx,x,y,dx,dy,s,col){var l=Math.hypot(dx,dy);dx/=l;dy/=l;ctx.fillStyle=col;ctx.beginPath();ctx.moveTo(x+dx*s,y+dy*s);ctx.lineTo(x-dx*s-dy*s*0.8,y-dy*s+dx*s*0.8);ctx.lineTo(x-dx*s+dy*s*0.8,y-dy*s-dx*s*0.8);ctx.closePath();ctx.fill();}
  function txt(ctx,str,x,y,sz,col,a,al){ctx.font="500 "+sz.toFixed(1)+"px 'IBM Plex Mono', ui-monospace, Menlo, monospace";ctx.textAlign=al||"left";ctx.textBaseline="middle";ctx.fillStyle=rgba(col,a);ctx.fillText(str,x,y);}
  function eb(ctx,str,x,y,sz,col,a,show,al){if(!show)return;if("letterSpacing" in ctx)ctx.letterSpacing=(sz*0.08).toFixed(1)+"px";txt(ctx,str.toUpperCase(),x,y,sz,col,a,al);if("letterSpacing" in ctx)ctx.letterSpacing="0px";}
  function frame(ctx,x0,y0,x1,y1,u,rad){ctx.fillStyle=rgba(CREAM,0.035);ctx.strokeStyle=rgba(LINE,0.6);ctx.lineWidth=1*u;ctx.beginPath();if(ctx.roundRect)ctx.roundRect(x0,y0,x1-x0,y1-y0,rad*u);else ctx.rect(x0,y0,x1-x0,y1-y0);ctx.fill();ctx.stroke();}
  // the AI co-scientist on a lab computer: a question, a numbered reasoning outline kept apart from its proposal, then recommended next steps
  function cosci(ctx,x0,y0,x1,y1,t,I,u){var sy1=y1-16*u;frame(ctx,x0,y0,x1,sy1,u,8);
    ctx.strokeStyle=rgba(LINE,0.6);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo((x0+x1)/2,sy1);ctx.lineTo((x0+x1)/2,y1-4*u);ctx.moveTo((x0+x1)/2-16*u,y1-4*u);ctx.lineTo((x0+x1)/2+16*u,y1-4*u);ctx.stroke();
    var pd=8*u,X=x0+pd,Wd=x1-x0-2*pd,lh=(sy1-y0-2*pd)/14,Y=function(k){return y0+pd+lh*(k+0.5);},show=(x1-x0)>110,sz=Math.min(8.6*u,lh*0.82);
    var ph=tmr.cos%1,cyc=Math.floor(tmr.cos),fade=ph>0.9?Math.max(0,1-(ph-0.9)/0.08):1;
    function on(k){return Math.max(0,Math.min(1,(ph-0.03-k*0.038)/0.05))*fade;}
    function bar(k,x,w,col,al){var g=on(k);if(g<=0)return;ctx.fillStyle=rgba(col,al*g);ctx.fillRect(x,Y(k)-1.3*u,w*Math.min(1,g*1.4),2.6*u);}
    function label(k,str,col){var g=on(k);if(g<=0)return;if(show)txt(ctx,str,X,Y(k),sz,col,0.95*g);else{ctx.fillStyle=rgba(col,0.9*g);ctx.fillRect(X,Y(k)-1.5*u,Wd*0.35,3*u);}}
    function wid(k,lo){return lo+(1-lo)*((Math.sin(cyc*7.3+k*3.1)+1)/2);}
    label(0,"Question",TEAL);bar(1,X,Wd*wid(1,0.6),CREAM,0.55);
    label(2,"Reasoning",LINE);var g0=on(3);if(g0>0){ctx.strokeStyle=rgba(LINE,0.7*g0);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo(X+2*u,Y(3)-lh*0.4);ctx.lineTo(X+2*u,Y(5)+lh*0.4);ctx.stroke();}
    for(var k=3;k<=5;k++){var g=on(k);if(g>0&&show)txt(ctx,String(k-2),X+7*u,Y(k),sz*0.9,LINE,0.9*g);else if(g>0){ctx.fillStyle=rgba(LINE,0.9*g);ctx.fillRect(X+6*u,Y(k)-1.2*u,2.4*u,2.4*u);}bar(k,X+(show?16:12)*u,(Wd-(show?16:12)*u)*wid(k,0.45),CREAM,0.4);}
    var gd=on(6);if(gd>0){ctx.setLineDash&&ctx.setLineDash([3*u,3*u]);ctx.strokeStyle=rgba(LINE,0.6*gd);ctx.beginPath();ctx.moveTo(X,Y(6));ctx.lineTo(X+Wd,Y(6));ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);}
    label(7,"Proposal",GOLD);var gp=on(8);if(gp>0){var pul=0.6+0.4*Math.sin(t*5);ctx.fillStyle=rgba(GOLD,0.08*gp);ctx.strokeStyle=rgba(GOLD,(0.55+0.4*pul)*gp);ctx.lineWidth=1.3*u;ctx.beginPath();ctx.rect(X,Y(8)-lh*0.45,Wd,lh*1.9);ctx.fill();ctx.stroke();}
    bar(8,X+5*u,(Wd-10*u)*wid(8,0.55),GOLD,0.85);bar(9,X+5*u,(Wd-10*u)*wid(9,0.35),GOLD,0.6);
    label(11,"Next steps",LEAF);
    [12,13].forEach(function(k){var g=on(k);if(g<=0)return;arrow(ctx,X+3*u,Y(k),1,0,3*u,rgba(LEAF,g));bar(k,X+10*u,(Wd-10*u)*wid(k,0.4),LEAF,0.7);});
    var o=[];for(var j=0;j<6;j++)o.push({x:x0,y:Y(1+j)});return o;}
  // closed-loop control of a production line: batch quality against its target band, proposed settings, and an engineer's approval
  function control(ctx,x0,y0,x1,y1,t,I,u){frame(ctx,x0,y0,x1,y1,u,4);
    var pd=8*u,X=x0+pd,Wd=x1-x0-2*pd,lh=(y1-y0-2*pd)/14,Y=function(k){return y0+pd+lh*(k+0.5);},show=(x1-x0)>110,sz=Math.min(8.6*u,lh*0.82);
    function label(k,str,col){if(show)txt(ctx,str,X,Y(k),sz,col,0.95);else{ctx.fillStyle=rgba(col,0.9);ctx.fillRect(X,Y(k)-1.5*u,Wd*0.35,3*u);}}
    var bt=tmr.ctl,n=Math.floor(bt),fr=bt-n;
    eb(ctx,"3 Twinned",X,Y(0),sz,TEAL,0.95,show);
    var cy0=Y(1)-lh*0.3,cy1=Y(6)+lh*0.3,cm=(cy0+cy1)/2,band=(cy1-cy0)*0.16;
    ctx.fillStyle=rgba(TEAL,0.12);ctx.fillRect(X,cm-band,Wd,band*2);
    ctx.strokeStyle=rgba(LINE,0.7);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo(X,cy0);ctx.lineTo(X,cy1);ctx.lineTo(X+Wd,cy1);ctx.stroke();
    ctx.setLineDash&&ctx.setLineDash([3*u,3*u]);ctx.strokeStyle=rgba(TEAL,0.8);ctx.beginPath();ctx.moveTo(X,cm);ctx.lineTo(X+Wd,cm);ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);
    var NB=11,amp=(cy1-cy0)*0.46;
    // each dot is a measured batch; the dashed line is the twin's prediction, with a tick for its error against the measurement
    var tw=[];
    for(var j=0;j<NB;j++){var b=n-j;if(b<0)break;var A=0.13+0.87*Math.exp(-b/9),dv=Math.sin(b*12.9898)*0.75+Math.sin(b*4.1+1.3)*0.25,yy=cm+dv*A*amp,xx=X+Wd*(1-(j+fr)/NB)-3*u;
      if(xx<X+3*u)continue;var er=(Math.sin(b*7.77+0.4))*amp*(0.05+0.18*Math.exp(-b/12)),py=yy+er,inb=Math.abs(yy-cm)<=band,al=j===0?Math.min(1,fr*4):1;tw.push([xx,py]);
      ctx.strokeStyle=rgba(LINE,0.55*al);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo(xx,yy);ctx.lineTo(xx,py);ctx.stroke();
      ctx.fillStyle=rgba(inb?TEAL:GOLD,0.9*al);ctx.beginPath();ctx.arc(xx,yy,2.6*u,0,2*PI);ctx.fill();}
    if(tw.length>1){ctx.setLineDash&&ctx.setLineDash([2*u,2*u]);ctx.strokeStyle=rgba(LEAF,0.95);ctx.lineWidth=1.3*u;ctx.beginPath();tw.forEach(function(q,k){if(k)ctx.lineTo(q[0],q[1]);else ctx.moveTo(q[0],q[1]);});ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);}
    eb(ctx,"4 Closed loop",X,Y(7),sz,GOLD,0.95,show);
    var cyc=Math.floor(n/3),cf=((n%3)+fr)/3;
    for(var k=0;k<3;k++){var yk=Y(8+k),p0=0.25+0.5*(Math.sin((cyc-1)*5.7+k*2.3)+1)/2,p1=0.25+0.5*(Math.sin(cyc*5.7+k*2.3)+1)/2,e=Math.min(1,cf/0.35),ee=e*e*(3-2*e),pos=p0+(p1-p0)*ee;
      ctx.strokeStyle=rgba(LINE,0.6);ctx.lineWidth=1.4*u;ctx.beginPath();ctx.moveTo(X,yk);ctx.lineTo(X+Wd,yk);ctx.stroke();
      ctx.fillStyle=rgba(e<1?GOLD:TEAL,0.95);ctx.beginPath();ctx.arc(X+Wd*pos,yk,3.4*u,0,2*PI);ctx.fill();}
    var ga=cf>0.45?Math.min(1,(cf-0.45)/0.12):0,yk2=Y(12.4),r0=5.5*u;
    ctx.strokeStyle=rgba(TEAL,0.25+0.75*ga);ctx.fillStyle=rgba(TEAL,0.15*ga);ctx.lineWidth=1.4*u;ctx.beginPath();ctx.arc(X+r0,yk2,r0,0,2*PI);ctx.fill();ctx.stroke();
    if(ga>0){ctx.strokeStyle=rgba(TEAL,ga);ctx.beginPath();ctx.moveTo(X+r0-2.6*u,yk2+0.2*u);ctx.lineTo(X+r0-0.6*u,yk2+2.2*u);ctx.lineTo(X+r0+2.8*u,yk2-2.2*u);ctx.stroke();}
    if(show)txt(ctx,"Engineer approves",X+2*r0+5*u,yk2,sz*0.92,ga>0?TEAL:LINE,0.35+0.6*ga);
    var o=[];for(var j2=0;j2<6;j2++)o.push({x:x0,y:Y(1+j2)});return o;}
  this.draw=function(ctx,W,H,t){
    sim.modelFrac=L.aiX1+0.03;
    if(!init){sim.view(W,H);init=true;sim.pts.forEach(function(p){p.x=sim.modelX;p.y=0;p.z=0;});}
    var I=it(),N=nodes(W,H),v0=null;
    sim.draw(ctx,W,H,t,function(ctx,v){setPal(pal);v0=v;var u=v.u,cx=W*v.cx,topY=H*L.top,railY=H*L.rail,dX=W*L.deckX,dW=W*L.deckW,dH=H*0.3,dY=H*0.5-dH/2;
      ctx.setLineDash&&ctx.setLineDash([5*u,5*u]);ctx.strokeStyle=rgba(LINE,0.55);ctx.lineWidth=1.2*u;
      var aiOut=[W*L.aiX1,H/2];
      ctx.beginPath();ctx.moveTo(aiOut[0]+8*u,H/2);ctx.lineTo(aiOut[0]+18*u,H/2);ctx.lineTo(aiOut[0]+18*u,topY);ctx.lineTo(cx,topY);ctx.lineTo(cx,topY+14*u);ctx.stroke();
      ctx.beginPath();ctx.moveTo(W*0.97,railY);ctx.lineTo(dX,railY);ctx.lineTo(dX,dY+dH+6*u);ctx.stroke();
      ctx.setLineDash&&ctx.setLineDash([]);
      arrow(ctx,(aiOut[0]+cx)/2,topY,1,0,5*u,rgba(GOLD,0.9));arrow(ctx,cx,topY+12*u,0,1,5*u,rgba(GOLD,0.9));
      arrow(ctx,W*0.6,railY,-1,0,5*u,rgba(TEAL,0.95));arrow(ctx,W*0.3,railY,-1,0,5*u,rgba(TEAL,0.95));arrow(ctx,dX,dY+dH+10*u,0,-1,5*u,rgba(TEAL,0.95));
      // data layer: a deck of records that thickens as data arrives
      var behind=Math.round(3+12*I);for(var b=behind;b>=1;b--){var o=b*3.2*u;ctx.strokeStyle=rgba(LINE,0.5*(1-b/(behind+2)));ctx.lineWidth=1*u;ctx.strokeRect(dX-dW/2-o,dY-o,dW,dH);}
      var per=2.2,idx=Math.floor(t/per),ph=(t%per)/per,sl=Math.min(1,ph/0.18);
      card(ctx,dX-dW/2,dY-(1-sl)*12*u,dW,dH,idx%4,0.4+0.6*sl,u,idx);
      var cw=dW*0.42,chh=dH*0.36;card(ctx,dX-dW/2+4*u,dY+dH+16*u,cw,chh,(idx+1)%4,0.55,u,idx+1);card(ctx,dX+dW/2-cw-4*u,dY+dH+16*u,cw,chh,(idx+2)%4,0.55,u,idx+2);
      card(ctx,dX-dW/2+4*u,dY-chh-16*u,cw,chh,(idx+3)%4,0.55,u,idx+3);card(ctx,dX+dW/2-cw-4*u,dY-chh-16*u,cw,chh,(idx+5)%4,0.55,u,idx+5);
      // AI layer: a neural network whose activity waves pass from inputs to outputs
      var fx0=W*L.aiX0-10*u,fx1=W*L.aiX1+10*u,fy0=H*0.26,fy1=H*0.74,ins;
      if(d.mid==="cosci")ins=cosci(ctx,fx0,H*0.25,fx1,H*0.78,t,I,u);
      else if(d.mid==="control")ins=control(ctx,fx0,H*0.2,fx1,H*0.8,t,I,u);
      else{
      ctx.fillStyle=rgba(CREAM,0.035);ctx.strokeStyle=rgba(LINE,0.6);ctx.lineWidth=1*u;
      ctx.beginPath();if(ctx.roundRect)ctx.roundRect(fx0,fy0,fx1-fx0,fy1-fy0,10*u);else ctx.rect(fx0,fy0,fx1-fx0,fy1-fy0);ctx.fill();ctx.stroke();
      var wv=tmr.wave%1.5*5-0.5;function act(c){return Math.exp(-Math.pow(wv-c,2)*1.6);}
      ctx.lineWidth=0.6*u;N.forEach(function(a,ia){N.forEach(function(b2,ib){if(b2.c!==a.c+1)return;var e=Math.min(act(a.c),act(b2.c))*W8[(ia*7+ib)%24];ctx.strokeStyle=rgba(e>0.2?GOLD:LINE,0.08+0.55*e);ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b2.x,b2.y);ctx.stroke();});});
      N.forEach(function(n,k){var a=act(n.c)*W8[k%24];ctx.fillStyle=rgba(GOLD,0.12+0.8*a);ctx.strokeStyle=rgba(TEAL,0.95);ctx.lineWidth=1*u;ctx.beginPath();ctx.arc(n.x,n.y,(2.4+1.1*a)*u,0,2*PI);ctx.fill();ctx.stroke();});
      // data packets: records travel from the data layer into the network inputs
      ins=N.filter(function(n){return n.c===0;});}
      var big=W>=560,ls=Math.min(8.2*u,12.5);
      if(d.mid==="control"){
        eb(ctx,"2 Recorded",dX,H*0.115,ls,TEAL,0.95,big,"center");
        eb(ctx,"1 Instrumented",W*0.97,railY+11*u,ls,TEAL,0.95,big,"right");}
      if(d.mid==="cosci"){
        // the whole loop sits inside the lab: nothing leaves it
        var bx0=4*u,by0=4*u,bx1=W-4*u,by1=H-4*u;ctx.setLineDash&&ctx.setLineDash([7*u,5*u]);ctx.strokeStyle=rgba(TEAL,0.55);ctx.lineWidth=1.2*u;ctx.beginPath();if(ctx.roundRect)ctx.roundRect(bx0,by0,bx1-bx0,by1-by0,12*u);else ctx.rect(bx0,by0,bx1-bx0,by1-by0);ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);
        var lx=bx0+14*u,ly=by0+13*u;ctx.strokeStyle=rgba(TEAL,0.95);ctx.lineWidth=1.3*u;ctx.beginPath();ctx.arc(lx,ly-2.5*u,3*u,PI,2*PI);ctx.stroke();ctx.fillStyle=rgba(TEAL,0.95);ctx.fillRect(lx-4.5*u,ly-2.5*u,9*u,7*u);
        eb(ctx,"Your lab · your data stays local",lx+9*u,ly+1*u,ls,TEAL,0.95,true);
        eb(ctx,"Your past data counts",dX,H*0.14,ls,TEAL,0.95,big,"center");
        // your own agents: tabs on the co-scientist, the active one changes, and one more can be added
        var ax0=fx0,ax1=fx1,ay=H*0.205,ah=Math.min(15*u,H*0.06),gap=4*u,na=4,aw=(ax1-ax0-gap*(na-1))/na,act=Math.floor(tmr.cos)%3;
        eb(ctx,"Build your own agents",(ax0+ax1)/2,ay-ah/2-8*u,ls,GOLD,0.95,big,"center");
        for(var k=0;k<na;k++){var x=ax0+k*(aw+gap),on=k===act;
          if(k===na-1){ctx.setLineDash&&ctx.setLineDash([2*u,2*u]);ctx.strokeStyle=rgba(LINE,0.8);ctx.lineWidth=1*u;ctx.strokeRect(x,ay-ah/2,aw,ah);ctx.setLineDash&&ctx.setLineDash([]);
            ctx.beginPath();ctx.moveTo(x+aw/2-3.5*u,ay);ctx.lineTo(x+aw/2+3.5*u,ay);ctx.moveTo(x+aw/2,ay-3.5*u);ctx.lineTo(x+aw/2,ay+3.5*u);ctx.stroke();continue;}
          ctx.fillStyle=rgba(on?GOLD:CREAM,on?0.16:0.04);ctx.strokeStyle=rgba(on?GOLD:LINE,on?0.95:0.6);ctx.lineWidth=(on?1.4:1)*u;ctx.beginPath();ctx.rect(x,ay-ah/2,aw,ah);ctx.fill();ctx.stroke();
          var hx=x+aw/2,hs=Math.min(aw,ah)*0.32;ctx.strokeStyle=rgba(on?GOLD:LINE,0.95);ctx.lineWidth=1.1*u;ctx.strokeRect(hx-hs,ay-hs*0.75,hs*2,hs*1.5);
          ctx.fillStyle=rgba(on?GOLD:LINE,0.95);ctx.fillRect(hx-hs*0.55,ay-hs*0.2,hs*0.3,hs*0.3);ctx.fillRect(hx+hs*0.25,ay-hs*0.2,hs*0.3,hs*0.3);
          ctx.beginPath();ctx.moveTo(hx,ay-hs*0.75);ctx.lineTo(hx,ay-hs*1.15);ctx.stroke();}
        // more accurate on your science: error falls as your own results come in
        var gy0=H*0.815,gy1=H*0.885,gx0=fx0+4*u,gx1=fx1-4*u;
        eb(ctx,"More accurate on your science",(fx0+fx1)/2,H*0.8-2*u,ls*0.92,LEAF,0.95,big,"center");
        ctx.strokeStyle=rgba(LINE,0.7);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo(gx0,gy0+4*u);ctx.lineTo(gx0,gy1);ctx.lineTo(gx1,gy1);ctx.stroke();
        ctx.strokeStyle=rgba(LEAF,0.95);ctx.lineWidth=1.5*u;ctx.beginPath();var npt=Math.max(2,Math.round(4+26*I));for(var q=0;q<=npt;q++){var xq=q/30,acc=1-Math.exp(-xq*2.4)*0.85+0.03*Math.sin(q*2.1),xx2=gx0+(gx1-gx0)*xq,yy2=gy1-(gy1-gy0-4*u)*acc*0.95;if(q)ctx.lineTo(xx2,yy2);else ctx.moveTo(xx2,yy2);}ctx.stroke();}
      inP.forEach(function(p){var s=[dX+dW/2,dY+dH*(0.15+0.7*p.a)],e=ins[Math.floor(p.b*ins.length)],q=bez(s,[(s[0]+e.x)/2,s[1]],[e.x-4*u,e.y],p.u);
        var a=Math.min(1,p.u*5,(1-p.u)*5);ctx.fillStyle=rgba(CREAM,0.06*a);ctx.strokeStyle=rgba(COLS[(p.ty||0)%3],0.9*a);ctx.lineWidth=1*u;ctx.beginPath();ctx.rect(q[0]-5*u,q[1]-3.5*u,10*u,7*u);ctx.fill();ctx.stroke();
        ctx.fillStyle=rgba(COLS[(p.ty||0)%3],0.9*a);ctx.fillRect(q[0]-3*u,q[1]-1.5*u,6*u,1.2*u);ctx.fillRect(q[0]-3*u,q[1]+0.8*u,4*u,1.2*u);});
      // design packets: from the network to the material or plant
      fwP.forEach(function(p){var q=poly([[aiOut[0]+18*u,H/2],[aiOut[0]+18*u,topY],[cx,topY],[cx,topY+14*u]],p.u),a=Math.min(1,p.u*6,(1-p.u)*6),s=4.2*u;
        ctx.fillStyle=rgba(GOLD,0.95*a);ctx.beginPath();ctx.moveTo(q[0],q[1]-s);ctx.lineTo(q[0]+s,q[1]);ctx.lineTo(q[0],q[1]+s);ctx.lineTo(q[0]-s,q[1]);ctx.closePath();ctx.fill();});
    });
    // sensors on the material or plant, sending readings back to the data layer
    var c=sim.cur,v=v0;if(!v)return;var u=v.u,railY=H*L.rail,dX=W*L.deckX,dY=H*0.5+H*0.15;
    function emit(k,x,y,gap){if(t-sensT[k]>gap&&c.f>0.6){sensT[k]=t;rtP.push({u:0,x:x,y:y});}}
    if(c&&c.sh&&c.f>0.25&&c.sh.kind==="plant"&&c.sh.sensors){var a=Math.min(1,(c.f-0.25)/0.5);
      c.sh.sensors.slice(0,5).forEach(function(P,k){var s=v.pr(c.R(P));
        ctx.setLineDash&&ctx.setLineDash([2*u,4*u]);ctx.strokeStyle=rgba(TEAL,0.35*a);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo(s[0],s[1]+7*u);ctx.lineTo(s[0],railY);ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);
        ctx.fillStyle=rgba(CREAM,0.08*a);ctx.strokeStyle=rgba(TEAL,a);ctx.lineWidth=1.5*u;ctx.beginPath();ctx.arc(s[0],s[1],6*u,0,2*PI);ctx.fill();ctx.stroke();
        ctx.fillStyle=rgba(TEAL,a);ctx.beginPath();ctx.arc(s[0],s[1],2.2*u,0,2*PI);ctx.fill();
        var ph=((t*0.9+k*0.37)%1);ctx.strokeStyle=rgba(TEAL,a*(1-ph));ctx.lineWidth=1.2*u;ctx.beginPath();ctx.arc(s[0],s[1],(7+ph*10)*u,-PI*0.45,-PI*0.05);ctx.stroke();
        emit(k,s[0],s[1],(1.9-1.0*it())+k*0.07);});}
    else if(c&&c.sh&&c.f>0.25&&c.sh.kind==="cell"&&c.sh.leads){var a3=Math.min(1,(c.f-0.25)/0.5),T1=v.pr(c.R(c.sh.leads[0])),T2=v.pr(c.R(c.sh.leads[1])),bw=46*u,bh=34*u,bx=W*v.cx+1.05*v.S,by=H*0.5-bh/2;
      // the cell is tested on a battery cycler: leads to the terminals, and its charge and discharge curve
      ctx.strokeStyle=rgba(GOLD,0.8*a3);ctx.lineWidth=1.4*u;ctx.beginPath();ctx.moveTo(T1[0],T1[1]);ctx.lineTo(T1[0],T1[1]-14*u);ctx.lineTo(bx+bw*0.3,T1[1]-14*u);ctx.lineTo(bx+bw*0.3,by);ctx.stroke();
      ctx.strokeStyle=rgba(TEAL,0.8*a3);ctx.beginPath();ctx.moveTo(T2[0],T2[1]);ctx.lineTo(bx+bw*0.7,T2[1]);ctx.lineTo(bx+bw*0.7,by+bh);ctx.stroke();
      ctx.fillStyle=rgba(CREAM,0.07*a3);ctx.strokeStyle=rgba(TEAL,a3);ctx.lineWidth=1.3*u;ctx.beginPath();ctx.rect(bx,by,bw,bh);ctx.fill();ctx.stroke();
      ctx.strokeStyle=rgba(GOLD,a3);ctx.lineWidth=1.2*u;ctx.beginPath();for(var q=0;q<=40;q++){var ph=(q/40*3+t*0.4)%1,yy=ph<0.5?(0.85-0.6*Math.pow(ph*2,0.35)):(0.25+0.6*Math.pow((ph-0.5)*2,2.5));var xx=bx+3*u+(bw-6*u)*q/40,y3=by+bh*yy;if(q)ctx.lineTo(xx,y3);else ctx.moveTo(xx,y3);}ctx.stroke();
      ctx.setLineDash&&ctx.setLineDash([2*u,4*u]);ctx.strokeStyle=rgba(TEAL,0.4*a3);ctx.beginPath();ctx.moveTo(bx+bw/2,by+bh);ctx.lineTo(bx+bw/2,railY);ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);
      emit(0,bx+bw/2,by+bh,1.3-0.6*it());}
    else if(c&&c.sh&&c.f>0.25&&c.sh.kind==="mat"){var a2=Math.min(1,(c.f-0.25)/0.5),cxs=W*v.cx,ext=1.25*v.S,src=[cxs-ext,railY-22*u],ctr=[cxs,H*0.5],det=[cxs+ext-34*u,railY-46*u];
      // a measurement: a beam from a source hits the material, scattered rays reach a detector that records a pattern
      ctx.fillStyle=rgba(CREAM,0.06*a2);ctx.strokeStyle=rgba(TEAL,a2);ctx.lineWidth=1.3*u;ctx.beginPath();ctx.rect(src[0]-9*u,src[1]-6*u,18*u,12*u);ctx.fill();ctx.stroke();
      ctx.setLineDash&&ctx.setLineDash([6*u,4*u]);ctx.lineDashOffset=-t*20*u;ctx.strokeStyle=rgba(GOLD,0.7*a2);ctx.lineWidth=1.4*u;ctx.beginPath();ctx.moveTo(src[0]+9*u,src[1]);ctx.lineTo(ctr[0],ctr[1]);ctx.stroke();
      ctx.strokeStyle=rgba(GOLD,0.35*a2);ctx.lineWidth=1*u;[-14,0,14].forEach(function(o){ctx.beginPath();ctx.moveTo(ctr[0],ctr[1]);ctx.lineTo(det[0],det[1]+o*u+12*u);ctx.stroke();});
      ctx.setLineDash&&ctx.setLineDash([]);ctx.lineDashOffset=0;
      var dw=34*u,dh=26*u;ctx.fillStyle=rgba(CREAM,0.07*a2);ctx.strokeStyle=rgba(TEAL,a2);ctx.lineWidth=1.3*u;ctx.beginPath();ctx.rect(det[0],det[1],dw,dh);ctx.fill();ctx.stroke();
      ctx.strokeStyle=rgba(GOLD,a2);ctx.lineWidth=1.2*u;ctx.beginPath();for(var q=0;q<=20;q++){var xx=det[0]+3*u+(dw-6*u)*q/20,pk=Math.exp(-Math.pow(q-5,2)/1.2)+0.7*Math.exp(-Math.pow(q-11,2)/1)+0.45*Math.exp(-Math.pow(q-16,2)/1.1),yy=det[1]+dh-4*u-pk*(dh-9*u)*(0.75+0.25*Math.sin(t*2));if(q)ctx.lineTo(xx,yy);else ctx.moveTo(xx,yy);}ctx.stroke();
      ctx.setLineDash&&ctx.setLineDash([2*u,4*u]);ctx.strokeStyle=rgba(TEAL,0.4*a2);ctx.beginPath();ctx.moveTo(det[0]+dw/2,det[1]+dh);ctx.lineTo(det[0]+dw/2,railY);ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);
      emit(0,det[0]+dw/2,det[1]+dh,1.3-0.6*it());}
    else if(c&&c.sh&&c.f>0.25&&c.sh.kind==="pol"){var a4=Math.min(1,(c.f-0.25)/0.5),cxs4=W*v.cx,ext4=1.25*v.S,bw4=58*u,bh4=42*u,bx4=cxs4+ext4-bw4,by4=railY-bh4-12*u,Ld=c.sh.leads?v.pr(c.R(c.sh.leads[0])):[cxs4,H*0.5];
      // the catalyst is tested as an electrode: cell voltage against current, lower is better
      ctx.strokeStyle=rgba(GOLD,0.8*a4);ctx.lineWidth=1.4*u;ctx.beginPath();ctx.moveTo(Ld[0],Ld[1]);ctx.lineTo(bx4+bw4*0.5,Ld[1]);ctx.lineTo(bx4+bw4*0.5,by4);ctx.stroke();
      ctx.fillStyle=rgba(CREAM,0.07*a4);ctx.strokeStyle=rgba(TEAL,a4);ctx.lineWidth=1.3*u;ctx.beginPath();ctx.rect(bx4,by4,bw4,bh4);ctx.fill();ctx.stroke();
      ctx.strokeStyle=rgba(LINE,0.7*a4);ctx.lineWidth=1*u;ctx.beginPath();ctx.moveTo(bx4+5*u,by4+5*u);ctx.lineTo(bx4+5*u,by4+bh4-5*u);ctx.lineTo(bx4+bw4-4*u,by4+bh4-5*u);ctx.stroke();
      function curve(drop,col,al,dash){ctx.setLineDash&&ctx.setLineDash(dash?[3*u,3*u]:[]);ctx.strokeStyle=rgba(col,al*a4);ctx.lineWidth=1.3*u;ctx.beginPath();
        for(var q=0;q<=24;q++){var x=q/24,vv=0.25+0.25*Math.log(1+12*x)/Math.log(13)+0.35*x-drop*(0.08+0.14*x),xx=bx4+7*u+(bw4-13*u)*x,yy=by4+bh4-7*u-(bh4-14*u)*vv;if(q)ctx.lineTo(xx,yy);else ctx.moveTo(xx,yy);}ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);}
      curve(0,LINE,0.8,true);curve((c.sh.pol||0)*Math.min(1,c.pt/2.2),GOLD,1,false);
      ctx.setLineDash&&ctx.setLineDash([2*u,4*u]);ctx.strokeStyle=rgba(TEAL,0.4*a4);ctx.beginPath();ctx.moveTo(bx4+bw4/2,by4+bh4);ctx.lineTo(bx4+bw4/2,railY);ctx.stroke();ctx.setLineDash&&ctx.setLineDash([]);
      emit(0,bx4+bw4/2,by4+bh4,1.3-0.6*it());}
    if(d.mid==="control"&&c&&c.sh&&c.sh.robot&&c.f>0.25&&W>=560){var ra=0.95*Math.min(1,(c.f-0.25)/0.5),rs=Math.min(8.2*u,12.5);eb(ctx,"5 Robotic",W*0.97,H*0.15,rs,GOLD,ra,true,"right");eb(ctx,"Workers kept clear",W*0.97,H*0.15+rs*1.5,rs*0.9,TEAL,ra,true,"right");}
    rtP.forEach(function(p){var q=poly([[p.x,p.y],[p.x,railY],[dX,railY],[dX,dY+8*u]],p.u),a=Math.min(1,p.u*8,(1-p.u)*8);
      ctx.fillStyle=rgba(CREAM,0.08*a);ctx.strokeStyle=rgba(TEAL,a);ctx.lineWidth=1.2*u;ctx.beginPath();ctx.arc(q[0],q[1],4.2*u,0,2*PI);ctx.fill();ctx.stroke();
      ctx.beginPath();ctx.moveTo(q[0]-2.6*u,q[1]+0.5*u);ctx.lineTo(q[0]-1*u,q[1]-1.5*u);ctx.lineTo(q[0]+0.6*u,q[1]+1*u);ctx.lineTo(q[0]+2.6*u,q[1]-1.2*u);ctx.stroke();});
  };
}


/* 13. relithiation: in LFP direct recycling, lithium from a solution refills the spent crystal */
D.push({title:"Relithiation",text:"Lithium moves from a solution back into the spent LFP crystal.",N:640,
  make:function(r,N){var o=olivine(),fw=[],li=[];o.pts.forEach(function(p){if(p[4]===CREAM)li.push(p);else fw.push(p);});
    var per=4,sites=[];for(var k=0;k<li.length;k+=per)sites.push(li.slice(k,k+per));
    var F=N-sites.length*per,fw2=[];for(var i=0;i<F;i++)fw2.push(fw[Math.floor(i*fw.length/F)]);
    var A=fw2.slice(),B=fw2.slice();
    sites.forEach(function(st,j){var keep=(j%5===0||j%7===0),cx=1.3+r()*0.3,cy=-0.45+r()*0.9;
      st.forEach(function(p,q){B.push([p[0],p[1],p[2],1.3,GOLD]);A.push(keep?[p[0],p[1],p[2],1.3,GOLD]:[cx+(q%2)*0.03,cy+(q>1?0.03:0),0,1.3,GOLD]);});});
    var bk=[[1.2,-0.6,0],[1.2,0.62,0],[1.7,0.62,0],[1.7,-0.6,0]],bsegs=[[bk[0],bk[1]],[bk[1],bk[2]],[bk[2],bk[3]]];
    var sh=[{pts:A,segs:o.segs.concat(bsegs)},{pts:B,segs:o.segs}];
    return {shapes:sh,seq:[["s",1.6],[0,3.6],[1,4.8]],rot:function(t,ph){return [0.25+Math.sin(t*0.4)*0.25,0.25];}};}});

/* 14. LFP direct recycling: the spent and restored crystal, then lab, pilot and plant, each feeding data back into one model */
D.push({title:"LFP from lab to plant",text:"Data from the crystal, the lab bench, the pilot line and the plant flows into one model, which plans the next batch.",
  N:900,flow:true,noText:true,accel:true,view:{cx:0.73,w:0.47,d:7,hk:0.72},
  make:function(r,N){
    var o=olivine(),fw=[],li=[];o.pts.forEach(function(p){if(p[4]===CREAM)li.push(p);else fw.push(p);});
    var per=4,sites=[];for(var k=0;k<li.length;k+=per)sites.push(li.slice(k,k+per));
    var F=N-sites.length*per,fw2=[];for(var i=0;i<F;i++)fw2.push(fw[Math.floor(i*fw.length/F)]);
    var A=fw2.slice(),B=fw2.slice();
    sites.forEach(function(st,j){var keep=(j%5===0||j%7===0),cx=1.3+r()*0.3,cy=-0.4+r()*0.85;
      st.forEach(function(p,q){B.push([p[0],p[1],p[2],1.3,GOLD]);A.push(keep?[p[0],p[1],p[2],1.3,GOLD]:[cx+(q%2)*0.03,cy+(q>1?0.03:0),0,1.3,GOLD]);});});
    var bk=[[1.2,-0.6,0],[1.2,0.62,0],[1.7,0.62,0],[1.7,-0.6,0]],bsegs=[[bk[0],bk[1]],[bk[1],bk[2]],[bk[2],bk[3]]];
    // fit both crystals with one transform, so the crystal does not jump between them
    var both=fitShape({pts:A.concat(B),segs:o.segs.concat(bsegs).concat(o.segs),kind:"mat"},N,"sway",0.4),ns=o.segs.length+bsegs.length;
    var spent={pts:both.pts.slice(0,N),segs:both.segs.slice(0,ns),kind:"mat"},fresh={pts:both.pts.slice(N),segs:both.segs.slice(ns),kind:"mat"};
    var sway=function(t){return [-0.35+Math.sin(t*0.45)*0.28,0.36];},xt=function(t){return [0.2+Math.sin(t*0.4)*0.22,0.25];};
    var L=[[spent,xt],[fresh,xt],[fitShape(lfpLab(r,N),N,"sway",0.4),sway],[fitShape(lfpPilot(r,N),N,"sway",0.4),sway],[fitShape(robotLine(r,N),N,"sway",0.4),sway],[fitShape(lfpPlant(r,N),N,"sway",0.4),sway]];
    var hold=[3.4,4.0,5.2,5.2,5.6,6.0],seq=[["s",1.4]];hold.forEach(function(h,k){seq.push([k,h]);});seq.push(["s",1.4]);
    return {shapes:L.map(function(l){return l[0];}),seq:seq,rot:function(t,ph){return L[ph][1](t);}};}});

/* 15. green hydrogen catalysts: a catalyst surface before and after improvement, a lab cell, a stack and a renewable plant, each feeding data back into one model */
D.push({title:"Catalysts for green hydrogen",text:"Data from the catalyst, the lab cell, the stack and the plant flows into one model, which proposes the next improvement.",
  N:900,flow:true,noText:true,accel:true,view:{cx:0.73,w:0.47,d:7,hk:0.72},
  make:function(r,N){
    var A=catSurface(r,N,false),B=catSurface(r,N,true);
    var both=fitShape({fn:function(i,t){return i<N?A.fn(i,t):B.fn(i-N,t);},segs:A.segs.concat(B.segs),leads:A.leads,la:0.35},N*2,"sway",0.45),ns=A.segs.length;
    function half(off,pol){return {fn:function(i,t){return both.fn(i+off,t);},segs:both.segs.slice(off?ns:0,off?undefined:ns),la:0.35,kind:"pol",pol:pol,leads:both.leads};}
    var before=half(0,0.25),after=half(N,1);
    var sway=function(t){return [-0.35+Math.sin(t*0.45)*0.28,0.36];},surf=function(t){return [0.25+Math.sin(t*0.35)*0.3,0.5];};
    var L=[[before,surf],[after,surf],[fitShape(h2Lab(r,N),N,"sway",0.4),sway],[fitShape(h2Stack(r,N),N,"sway",0.4),sway],[fitShape(h2Farm(r,N),N,"sway",0.4),sway]];
    var hold=[3.6,4.4,5.2,5.2,6.0],seq=[["s",1.4]];hold.forEach(function(h,k){seq.push([k,h]);});seq.push(["s",1.4]);
    return {shapes:L.map(function(l){return l[0];}),seq:seq,rot:function(t,ph){return L[ph][1](t);}};}});

/* 16. AI-native manufacturing: a lab setup, a pilot skid and production plants, each instrumented and feeding data back into one model */
function flowList(r,N,L,hold){
  var noH2=(typeof window!=="undefined"&&window.SITE&&window.SITE.showHydrogen===false);
  if(noH2){hold=hold.filter(function(h,k){return L[k][3]!=="h2";});L=L.filter(function(l){return l[3]!=="h2";});}
  var sh=L.map(function(l){return fitShape(l[1],N,l[0],0.4);}),rots=L.map(function(l){return l[2];});
  var seq=[["s",1.4]];hold.forEach(function(h,k){seq.push([k,h]);});seq.push(["s",1.4]);
  return {shapes:sh,seq:seq,rot:function(t,ph){return rots[ph](t);}};}
D.push({title:"AI-native production lines",text:"Data from the lab, the pilot line and every plant flows into one model, which sets up the next run.",
  N:900,flow:true,mid:"control",noText:true,accel:true,view:{cx:0.73,w:0.47,d:7,hk:0.72},
  make:function(r,N){var sway=function(t){return [-0.35+Math.sin(t*0.45)*0.28,0.36];};
    return flowList(r,N,[
      ["sway",roboLab(r,N),sway],
      ["sway",lfpPilot(r,N),sway],
      ["sway",robotLine(r,N),sway],
      ["sway",recyclePlant(r,N),sway],
      ["sway",refinery(r,N),sway],
      ["sway",h2Plant(r,N),sway,"h2"],
      ["sway",kilnLine(r,N),sway],
      ["sway",lfpPlant(r,N),sway]
    ],[4.4,5.0,5.6,4.6,4.4,4.4,4.2,5.4]);}});

/* 17. AI co-scientist: molecules, crystals, a protein and lab setups, with results from each going back into one model */
D.push({title:"An AI co-scientist for every lab",text:"Results from molecules, crystals and lab setups flow into one model, which proposes the next experiment.",
  N:900,flow:true,mid:"cosci",noText:true,accel:true,view:{cx:0.73,w:0.47,d:7,hk:0.72},
  make:function(r,N){
    function S(o){return {pts:sortX(fit(o.pts,N,r)),segs:o.segs,kind:o.kind};}
    var sway=function(t){return [-0.35+Math.sin(t*0.45)*0.28,0.36];},spinA=function(t){return [t*0.4,0.32];};
    return flowList(r,N,[
      ["spin",S(citricAcid()),spinA],
      ["sway",S(olivine()),function(t){return [0.35+Math.sin(t*0.45)*0.35,0.3];}],
      ["sway",gloveLab(r,N),sway],
      ["sway",S(protein()),function(t){return [0.25+Math.sin(t*0.5)*0.55,0.28];}],
      ["spin",S(perovskite()),function(t){return [t*0.3+0.4,0.4];},"h2"],
      ["sway",roboLab(r,N),sway],
      ["spin",S(graphiteLi()),function(t){return [t*0.35,0.38];}]
    ],[3.6,3.6,4.2,3.4,3.2,4.6,3.4]);}});

/* ---------- engine ---------- */
function Sim(d,seed,pal){
  setPal(pal);var r=rng(seed||7),N=d.N,cfg=d.make(r,N),pts=[],i;
  var scat=[];for(i=0;i<N;i++){var g=i%3;scat.push([(g-1)*1.05+gauss(r)*0.3,gauss(r)*0.33,gauss(r)*0.25,1.1,COLS[g]]);}
  for(i=0;i<N;i++){var s=scat[i];pts.push({x:s[0],y:s[1],z:s[2],sz:1.1,c:COLS[i%3].slice(),k:0.03+r()*0.04,w:r()*6.28});}
  var graphN=null;
  function nbrs(base){var out=[];for(var a=0;a<N;a++){var b1=-1,b2=-1,d1=1e9,d2=1e9;for(var b=0;b<N;b++){if(a===b)continue;var dx=base[a][0]-base[b][0],dy=base[a][1]-base[b][1],dz=base[a][2]-base[b][2],dd=dx*dx+dy*dy+dz*dz;
    if(dd<d1){d2=d1;b2=b1;d1=dd;b1=b;}else if(dd<d2){d2=dd;b2=b;}}out.push([b1,b2]);}return out;}
  if(d.graph){graphN={s:nbrs(scat)};cfg.shapes.forEach(function(sh,j){graphN[j]=nbrs(sh.pts);});}
  var total=cfg.seq.reduce(function(a,s){return a+s[1];},0),self_prog=0,me=this;
  this.d=d;this.pts=pts;this.N=N;
  this.state=function(t){var tt=t%total,ph=0;self_prog=tt/total;while(tt>cfg.seq[ph][1]){tt-=cfg.seq[ph][1];ph++;}return {seq:cfg.seq[ph],pt:tt};};
  function rotf(ay,ax){var ca=Math.cos(ay),sa=Math.sin(ay),cx=Math.cos(ax),sx=Math.sin(ax);return function(p){var x1=p[0]*ca+p[2]*sa,z1=-p[0]*sa+p[2]*ca;return [x1,p[1]*cx-z1*sx,p[1]*sx+z1*cx];};}
  this.step=function(t,dt,snap){setPal(pal);var st=this.state(t),key=st.seq[0],sh=key==="s"?null:cfg.shapes[key];
    var ang=sh?cfg.rot(t,key):[0,0],R=rotf(ang[0],ang[1]),boost=st.pt>Math.min(2.4,st.seq[1]*0.45)?0.22:0,km=d.accel?1+1.0*self_prog:1;this.prog=self_prog;
    for(var i=0;i<N;i++){var p=pts[i],b;
      if(!sh&&d.flow){b=scat[i];b=[(me.modelX||-1.2)+b[0]*0.05,b[1]*0.12,b[2]*0.1,0.45,b[4]];}
      else if(!sh){b=scat[i];b=[b[0]+0.05*Math.sin(t*0.6+p.w),b[1]+0.05*Math.cos(t*0.5+p.w),b[2],b[3],b[4]];}
      else{b=sh.fn?sh.fn(i,t):sh.pts[i];var q=R(b);b=[q[0],q[1],q[2],b[3],b[4]];}
      var k=snap?1:1-Math.pow(1-Math.min(0.9,(p.k+boost)*km),dt*60);
      p.x+=(b[0]-p.x)*k;p.y+=(b[1]-p.y)*k;p.z+=(b[2]-p.z)*k;p.sz+=((b[3]||1)-p.sz)*k;
      var tc=b[4]||COLS[i%3];var kc=snap?1:Math.min(1,k*0.6);p.c[0]+=(tc[0]-p.c[0])*kc;p.c[1]+=(tc[1]-p.c[1])*kc;p.c[2]+=(tc[2]-p.c[2])*kc;}
    var hd=st.seq[1],f=sh?Math.max(0,Math.min(1,(st.pt-Math.min(1.4,hd*0.3))/Math.min(1.2,hd*0.22))):0,fe=Math.min(1,hd*0.15);
    if(sh&&hd-st.pt<fe)f*=Math.max(0,(hd-st.pt)/fe);
    this.cur={sh:sh,key:key,R:R,f:f,pt:st.pt};};
  this.view=function(W,H){var vw=d.view,cxf=vw?vw.cx:0.5,S=vw?Math.min(W*vw.w/3.2,H/2.3*(vw.hk||1)):Math.min(W/3.3,H/2.25),u=Math.max(0.7,Math.min(W,H*1.6)/520);
    var PD=vw&&vw.d||4;function pr(p){var s=PD/(PD+p[2]);return [W*cxf+p[0]*S*s,H/2+p[1]*S*s,s];}
    if(this.modelFrac!=null)this.modelX=(W*this.modelFrac-W*cxf)/S;
    var self=this;return {S:S,u:u,pr:pr,cx:cxf,proj:function(p,flat){var q=self.cur.R(p);return pr(q);}};};
  this.draw=function(ctx,W,H,t,pre){setPal(pal);var v=this.view(W,H),c=this.cur;ctx.clearRect(0,0,W,H);if(pre)pre(ctx,v);setPal(pal);
    if(c.sh&&c.sh.segs&&c.f>0){ctx.strokeStyle=rgba(LINE,((c.sh.la||0.28)*c.f));ctx.lineWidth=1.1*v.u;ctx.beginPath();
      c.sh.segs.forEach(function(sg){var a=v.proj(sg[0]),b=v.proj(sg[1]);ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);});ctx.stroke();}
    if(graphN){var g=c.sh?graphN[c.key]:graphN.s;ctx.strokeStyle=rgba(LINE,0.16);ctx.lineWidth=0.8*v.u;ctx.beginPath();
      for(var i=0;i<this.N;i++){var a=v.pr([pts[i].x,pts[i].y,pts[i].z]);g[i].forEach(function(j){var b=v.pr([pts[j].x,pts[j].y,pts[j].z]);ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);});}ctx.stroke();}
    var order=pts.slice().sort(function(a,b){return b.z-a.z;});
    for(var n=0;n<order.length;n++){var p=order[n],s=v.pr([p.x,p.y,p.z]),al=Math.max(0.35,Math.min(1,0.75-p.z*0.35));
      ctx.fillStyle="rgba("+(p.c[0]|0)+","+(p.c[1]|0)+","+(p.c[2]|0)+","+al+")";ctx.beginPath();ctx.arc(s[0],s[1],Math.max(0.6,1.9*p.sz*s[2]*v.u),0,2*PI);ctx.fill();}
    if(c.sh&&c.sh.extra&&!d.noText)c.sh.extra(ctx,v,t,c.f,c.pt);
    if(c.sh&&c.sh.cap&&c.f>0&&!d.noText){ctx.font="500 "+Math.round(14*Math.max(0.8,v.u))+"px 'IBM Plex Mono',ui-monospace,monospace";ctx.textAlign="left";ctx.fillStyle=rgba(CREAM,0.85*c.f);ctx.fillText(c.sh.cap,14,H-14);}};
}

if(typeof module!=="undefined"){module.exports={D:D,Sim:Sim,Flow:Flow};return;}

/* ---------- page wiring ---------- */
function hx(h){h=h.replace("#","");return [parseInt(h.slice(0,2),16),parseInt(h.slice(2,4),16),parseInt(h.slice(4,6),16)];}
var reduce=window.matchMedia&&window.matchMedia("(prefers-reduced-motion: reduce)").matches;
var items=[];
document.querySelectorAll("canvas[data-design]").forEach(function(cv){var i=+cv.dataset.design,pal=null;if(cv.dataset.pal){var src=cv.dataset.pal;if(cv.dataset.palDark&&window.matchMedia&&window.matchMedia("(prefers-color-scheme: dark)").matches)src=cv.dataset.palDark;var q=JSON.parse(src);pal={c:q.c.map(hx),ink:hx(q.ink),dim:hx(q.dim),line:hx(q.line)};}var sim=D[i].flow?new Flow(D[i],11+i,pal):new Sim(D[i],11+i,pal);
  var it={cv:cv,sim:sim,on:false,t0:null};items.push(it);
  if("IntersectionObserver" in window){new IntersectionObserver(function(e){it.on=e[0].isIntersecting;}).observe(cv);}else it.on=true;});
function size(it){var dpr=Math.min(2,window.devicePixelRatio||1),w=it.cv.clientWidth,h=it.cv.clientHeight;if(it.cv.width!==Math.round(w*dpr)){it.cv.width=Math.round(w*dpr);it.cv.height=Math.round(h*dpr);}
  var ctx=it.cv.getContext("2d");ctx.setTransform(dpr,0,0,dpr,0,0);return {ctx:ctx,w:w,h:h};}
function still(){items.forEach(function(it){var seq=0,t=0;var s=it.sim;var tt=0;while(s.state(tt).seq[0]==="s")tt+=0.5;tt+=4;s.step(tt,0,true);var z=size(it);s.draw(z.ctx,z.w,z.h,tt);});}
if(reduce){still();window.addEventListener("resize",still);return;}
var last=null;
function loop(ts){var now=ts/1000,dt=last===null?1/60:Math.min(0.05,now-last);last=now;
  items.forEach(function(it){if(!it.on)return;if(it.t0===null)it.t0=now;var t=now-it.t0;it.sim.step(t,dt,false);var z=size(it);it.sim.draw(z.ctx,z.w,z.h,t);});
  requestAnimationFrame(loop);}
requestAnimationFrame(loop);
})();
