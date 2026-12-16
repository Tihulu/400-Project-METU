/* Spherical cutaway. Radius on the screen interpolates optical distance.
   The color bands sample |u|. The projection is schematic, not a ray trace. */
(() => {
  const tau = 2*Math.PI;
  const cos=Math.cos, sin=Math.sin;
  const X=330, Y=250, inner=86, outer=210;
  function paint(canvas, wave, tr) {
    const p=canvas.getContext('2d');
    const scale=Math.min(2.5, Math.max(1.25,devicePixelRatio||1));
    canvas.width=Math.round(660*scale);
    canvas.height=Math.round(510*scale);
    p.scale(scale,scale);
    let seed=725;
    const random=()=>{seed=(seed*1664525+1013904223)>>>0;return seed/4294967296};
    function ring(x,y,r,stroke,w=1) {
      p.strokeStyle=stroke;p.lineWidth=w;p.beginPath();p.arc(x,y,r,0,tau);p.stroke();
    }
    function glow(x,y,r,colors) {
      const g=p.createRadialGradient(x,y,0,x,y,r);
      for(const [f,c] of colors) g.addColorStop(f,c);
      p.fillStyle=g;p.beginPath();p.arc(x,y,r,0,tau);p.fill();
    }
    function path(points,color,width=1) {
      p.beginPath();for(const [x,y] of points)p.lineTo(x,y);
      p.strokeStyle=color;p.lineWidth=width;p.stroke();
    }
    glow(X,Y,249,[[0,'#16566b44'],[.6,'#196e8b44'],[1,'#0e577100']]);
    // A tilted cage of latitude and longitude lines provides depth.
    function net(radius,ink,alpha,tilt,twist,parts) {
      const r=radius;
      function xy(lat,lon) {
        const a=cos(lat)*cos(lon), b=sin(lat), c=cos(lat)*sin(lon);
        const v=b*cos(tilt)-c*sin(tilt);
        return [X+r*(a*cos(twist)-v*sin(twist)),Y+r*(a*sin(twist)+v*cos(twist))];
      }
      p.lineWidth=.65; p.strokeStyle=ink;
      for(let j=1;j<parts;j++){
        const lat=Math.asin(2*j/parts-1);
        p.globalAlpha=alpha*(.6+.4*cos(lat));
        p.beginPath();
        for(let i=0;i<=120;i++) p.lineTo(...xy(lat,tau*i/120));
        p.stroke();
      }
      for(let j=0;j<parts*2;j++){
        p.globalAlpha=alpha*(.5+.45*sin(j*tau/(parts*2)));
        p.beginPath();
        for(let i=0;i<=72;i++) p.lineTo(...xy((i/72-.5)*Math.PI,j*tau/(parts*2)));
        p.stroke();
      }
      p.globalAlpha=1;
    }
    p.setLineDash([2,5]);ring(X,Y,239,'#82c8dd33',1);p.setLineDash([]);
    for(let i=0;i<120;i++){
      const a=i/120*tau;
      const r=i%5?221:226;
      path([[X+218*cos(a),Y+218*sin(a)],[X+r*cos(a),Y+r*sin(a)]],i%5?'#7ec2db42':'#a2e3ed88',.8);
    }
    glow(X,Y,outer,[[0,'#051728'],[.64,'#092138'],[.85,'#0d3148'],[.974,'#235475'],[1,'#48829b']]);
    net(outer,'#6ac9ec',.22,.33,-.37,26);
    // A narrow radial cross-section of the standing wave repeated at every angle.
    p.globalCompositeOperation='lighter';
    for(let j=0;j<420;j++){
      const f=(j+.5)/420;
      const v=wave[Math.floor(f*(wave.length-1))];
      const intensity=Math.abs(v)**2;
      const rgb=v>0?'42,200,222':'255,150,77';
      ring(X,Y,inner+(outer-inner)*f,'rgba('+rgb+','+(.010+intensity*.15)+')',.65);
      if(j%3===0) {
        const rad=inner+(outer-inner)*f;
        p.beginPath();p.ellipse(X,Y,rad,rad*.36,-.37,0,tau);
        p.strokeStyle='rgba('+rgb+','+(.015+.14*intensity)+')';p.lineWidth=.8;p.stroke();
      }
    }
    for(let j=0;j<29000;j++){
      const a=random()*tau, f=random(), r=inner+(outer-inner)*f;
      const v=wave[Math.floor(f*(wave.length-1))];
      const bright=Math.abs(v)**2;
      const t=random();
      const y=sin(a)*r*(j%3===0?.34+random()*.09:1);
      const x=cos(a)*r;
      const size=random()*.9+.12;
      p.globalAlpha=bright*(.08+t*.87);
      p.fillStyle=v>0?'#99f5ff':'#ffb572';
      p.fillRect(X+x*cos(-.37)-y*sin(-.37),Y+x*sin(-.37)+y*cos(-.37),size,size);
    }
    p.globalAlpha=1;
    for(let j=1;j<wave.length-2;j++){
      if(wave[j]*wave[j+1]<0) {
        const r=inner+(outer-inner)*(j+Math.abs(wave[j])/(Math.abs(wave[j])+Math.abs(wave[j+1])))/(wave.length-1);
        ring(X,Y,r,'#aeedf940',.85);
      }
    }
    ring(X,Y,outer,'#a8f3ffb0',1.25);ring(X,Y,outer-3,'#7dedff80',.55);
    ring(X,Y,outer+2,'#80e4ff37',3);
    p.globalCompositeOperation='source-over';
    glow(X,Y,inner*1.50,[[0,'#ffb74f00'],[.61,'#ff7a3770'],[.68,'#ff9b4f8d'],[.75,'#fe74402a'],[1,'#ff6c2800']]);
    glow(X,Y,inner,[[0,'#020812'],[.7,'#0c101b'],[.88,'#271b1c'],[.98,'#8e462a'],[1,'#ffc794']]);
    net(inner,'#ffae65',.21,.33,-.37,18);
    ring(X,Y,inner,'#ffd7a3',1.9);ring(X,Y,inner+3,'#ffdcb683',1);
    // Reference ellipses cross in front of the sphere.
    for(const [r,a,w] of [[outer,0.52,1.15],[inner,0.84,1.35],[outer+62,.35,.8]]){
      p.beginPath();p.ellipse(X,Y,r,r*.345,-.37,0,Math.PI);
      p.strokeStyle=r===inner?'#ffc483':'#a4e7fd';p.globalAlpha=a;p.lineWidth=w;p.stroke();
      p.beginPath();p.ellipse(X,Y,r,r*.345,-.37,Math.PI,tau);
      p.globalAlpha=a*.23;p.stroke();
    }
    p.globalAlpha=1;
    for(let j=0;j<100;j++){
      const a=random()*tau,r=outer+62;
      const x=X+r*cos(a)*cos(-.37)-r*.345*sin(a)*sin(-.37),y=Y+r*cos(a)*sin(-.37)+r*.345*sin(a)*cos(-.37);
      p.fillStyle='#abfbff91';p.fillRect(x,y,1.3,1.3);
    }
    const label=(title,x,y,x1,y1,x2,color,align)=>{
      path([[x,y],[x1,y1],[x2,y1]],color,1);
      glow(x,y,9,[[0,color],[1,'#ffffff00']]);
      p.fillStyle='#fff';p.beginPath();p.arc(x,y,2.4,0,tau);p.fill();
      p.textAlign=align;p.fillStyle=color;p.font="600 "+(canvas.clientWidth<480?20:16)+"px 'DM Sans Variable', sans-serif";
      p.fillText(title,x2,y1-9);
    };
    label(tr?'İç duvar':'Inner wall',X-inner*.87,Y-inner*.49,129,161,13,'#ffd4a2','left');
    label(tr?'Dış duvar':'Outer wall',X+outer*.88,Y+outer*.475,565,397,647,'#abe9fa','right');
  }
  globalThis.paintCavity=paint;
})();
