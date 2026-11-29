// Riemann zeta in log form: returns [ln|zeta|, arg zeta]. Double precision.
var B=[1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6,-3617/510];
var C=[],f=1;for(var k=1;k<=8;k++){f*=(2*k-1)*(2*k);C.push(B[k-1]/f);}
var R=[0];for(k=1;k<8;k++)R.push(C[k]/C[k-1]);
function cmul(a,b){return [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];}
function cdiv(a,b){var d=b[0]*b[0]+b[1]*b[1];return [(a[0]*b[0]+a[1]*b[1])/d,(a[1]*b[0]-a[0]*b[1])/d];}
function cexp(a){var m=Math.exp(a[0]);return [m*Math.cos(a[1]),m*Math.sin(a[1])];}
function clog(a){return [Math.log(Math.hypot(a[0],a[1])),Math.atan2(a[1],a[0])];}
function npow(n,s){var l=Math.log(n);return cexp([-s[0]*l,-s[1]*l]);}  // n^{-s}
function zetaEM(s){ // valid for Re s >= 0.5 (s != 1)
  var t=Math.abs(s[1]),N=Math.max(12,Math.ceil(t/3)+12),S=[0,0];
  for(var n=1;n<N;n++){var p=npow(n,s);S[0]+=p[0];S[1]+=p[1];}
  var Ns=npow(N,s);                       // N^{-s}
  var tail=cdiv(cmul(Ns,[N,0]),[s[0]-1,s[1]]);  // N^{1-s}/(s-1)
  S[0]+=tail[0]+Ns[0]/2;S[1]+=tail[1]+Ns[1]/2;
  var T=cmul([C[0]*s[0],C[0]*s[1]],[Ns[0]/N,Ns[1]/N]);
  for(var k=1;k<=8;k++){S[0]+=T[0];S[1]+=T[1];if(k===8)break;
    var a=[s[0]+2*k-1,s[1]],b=[s[0]+2*k,s[1]],m=cmul(a,b);T=cmul(T,[m[0]*R[k]/(N*N),m[1]*R[k]/(N*N)]);}
  return S;
}
function lgamma(z){ // complex log Gamma, Re z >= 0.5
  var acc=[0,0],w=[z[0],z[1]];
  for(var j=0;j<8;j++){var l=clog(w);acc[0]+=l[0];acc[1]+=l[1];w=[w[0]+1,w[1]];}
  var lw=clog(w),zi=cdiv([1,0],w),zi2=cmul(zi,zi);
  var r=cmul([w[0]-0.5,w[1]],lw);r=[r[0]-w[0]+0.9189385332046727,r[1]-w[1]];
  var ser=cmul(zi,[1/12,0]),z3=cmul(zi,zi2);ser[0]-=z3[0]/360;ser[1]-=z3[1]/360;
  var z5=cmul(z3,zi2);ser[0]+=z5[0]/1260;ser[1]+=z5[1]/1260;var z7=cmul(z5,zi2);ser[0]-=z7[0]/1680;ser[1]-=z7[1]/1680;
  return [r[0]+ser[0]-acc[0],r[1]+ser[1]-acc[1]];
}
function logsinpi2(s){ // log sin(pi s/2)
  var a=Math.PI*s[0]/2,b=Math.PI*s[1]/2;
  if(b>15)return [b-Math.LN2,Math.PI/2-a];
  if(b<-15)return [-b-Math.LN2,a-Math.PI/2];
  return clog([Math.sin(a)*Math.cosh(b),Math.cos(a)*Math.sinh(b)]);
}
function logzeta(s){
  if(s[0]>=0.5)return clog(zetaEM(s));
  var u=[1-s[0],-s[1]],lz=clog(zetaEM(u)),lg=lgamma(u),ls=logsinpi2(s);
  var re=s[0]*Math.LN2+(s[0]-1)*Math.log(Math.PI)+ls[0]+lg[0]+lz[0];
  var im=s[1]*Math.LN2+s[1]*Math.log(Math.PI)+ls[1]+lg[1]+lz[1];
  return [re,im];
}
function theta(t){var a=Math.abs(t),v=a/2*Math.log(a/(2*Math.PI))-a/2-Math.PI/8+1/(48*a)+7/(5760*a*a*a);return t<0?-v:v;}
function hardyZ(t){var z=zetaEM([0.5,t]),th=theta(t);return z[0]*Math.cos(th)-z[1]*Math.sin(th);}
if(typeof module!=="undefined")module.exports={logzeta:logzeta,zetaEM:zetaEM,hardyZ:hardyZ,C:C,R:R};
