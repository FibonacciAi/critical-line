// Double-precision high-altitude zeta: approximate functional equation + first Riemann-Siegel correction.
function theta(t){var a=Math.abs(t),v=a/2*Math.log(a/(2*Math.PI))-a/2-Math.PI/8+1/(48*a)+7/(5760*a*a*a)+31/(80640*a*a*a*a*a);return t<0?-v:v;}
function psi(p){var c=Math.cos(2*Math.PI*p);if(Math.abs(c)<1e-6){p+=1e-6;c=Math.cos(2*Math.PI*p);}return Math.cos(2*Math.PI*(p*p-p-1/16))/c;}
function ZRS(t){var x=Math.sqrt(t/(2*Math.PI)),m=Math.floor(x),p=x-m,th=theta(t),s=0;
  for(var n=1;n<=m;n++)s+=Math.cos(th-t*Math.log(n))/Math.sqrt(n);
  return 2*s+((m-1)%2===0?1:-1)*Math.pow(2*Math.PI/t,0.25)*psi(p);}
function zetaAFE(sg,t){ // returns [re,im] of zeta(sg+it), t>0 large
  var x=Math.sqrt(t/(2*Math.PI)),m=Math.floor(x),p=x-m,A=[0,0],B=[0,0];
  for(var n=1;n<=m;n++){var l=Math.log(n),ph=t*l,a=Math.exp(-sg*l),b=Math.exp((sg-1)*l);A[0]+=a*Math.cos(-ph);A[1]+=a*Math.sin(-ph);B[0]+=b*Math.cos(ph);B[1]+=b*Math.sin(ph);}
  var L=Math.log(2*Math.PI/t),re=(sg-0.5)*L,im=t*L+t+Math.PI/4,cm=Math.exp(re);
  var cr=cm*Math.cos(im),ci=cm*Math.sin(im),z=[A[0]+cr*B[0]-ci*B[1],A[1]+cr*B[1]+ci*B[0]];
  var th=theta(t),c=((m-1)%2===0?1:-1)*Math.pow(2*Math.PI/t,0.25)*psi(p)*Math.pow(t/(2*Math.PI),(0.5-sg)/2);
  z[0]+=c*Math.cos(-th);z[1]+=c*Math.sin(-th);return z;}
if(typeof module!=="undefined")module.exports={ZRS:ZRS,zetaAFE:zetaAFE,theta:theta};
