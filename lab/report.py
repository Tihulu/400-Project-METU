# SPDX-License-Identifier: AGPL-3.0-only
"""Typeset both reports from the local data. Run python report.py after the scan.

Dependencies: numpy, matplotlib and reportlab. No network or system fonts.
"""
import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.mathtext import MathTextParser
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

ROOT = Path(__file__).resolve().parent
W, H = A4
L, R = 44, W-44
D = R-L
INK = '#102636'
GRAY = '#476072'
MINT = '#007872'
RUST = '#B94519'
GRID = '#CBD9DF'
SOFT = '#EFF6F5'
WHITE = '#FFFFFF'
TEXT = 'DejaVuSans'
BOLD = 'DejaVuSans-Bold'
TITLE = 'DejaVuSerif'
MONO = 'DejaVuSansMono'
WEB = 'https://tihulu.github.io/400-Project-METU/lab/'
GIT = 'https://github.com/Tihulu/400-Project-METU/tree/main/lab'
fonts = Path(mpl.get_data_path())/'fonts'/'ttf'
for name in (TEXT,BOLD,TITLE,MONO):
    pdfmetrics.registerFont(TTFont(name, str(fonts / (name+'.ttf'))))
math = MathTextParser('path')


def load(name):
    with (ROOT/name).open(encoding='ascii') as file:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(file)]


def flat(n):
    return 2*((n+1)/20)**2*np.sin(np.pi/(2*(n+1)))**2


def report(tr):
    def t(en, native):
        return native if tr else en

    def num(value, places=3):
        v = f'{value:.{places}f}'
        return v.replace('.',',') if tr else v

    def pc(value, places=2):
        return '%'+num(value,places) if tr else num(value,places)+'%'

    rows=load('results.csv')
    data=[d for d in rows if d['shots']==1024]
    first=data[0]
    ctl=load('control.csv')
    assert len(data)==40 and len(ctl)==39
    pdf=Canvas(str(ROOT/t('report.pdf','report.tr.pdf')),pagesize=A4,
               invariant=1,pageCompression=1)
    pdf.setAuthor('Çağıl Benibol')
    pdf.setTitle(t('Ground-state energy in a Schwarzschild shell',
                   'Schwarzschild geometrisinde temel durum enerjisi'))
    web=WEB+t('','tr.html')

    def label(x,y,string,size=10,font=TEXT,color=INK,align='left',url=None):
        width=pdfmetrics.stringWidth(string,font,size)
        x-=width*dict(left=0,center=.5,right=1)[align]
        if x<L-5 or x+width>R+5:
            raise ValueError((x,x+width,string))
        pdf.setFillColor(HexColor(color))
        pdf.setFont(font,size)
        pdf.drawString(x,H-y,string)
        if url:
            pdf.linkURL(url,(x,H-y-3,x+width,H-y+size),relative=0,thickness=0)

    def para(y,string,x=L,width=D,size=10.4,leading=15.3,color=INK,limit=None):
        line=''
        for word in string.split():
            test=(line+' '+word).strip()
            if pdfmetrics.stringWidth(test,TEXT,size)>width:
                label(x,y,line,size,TEXT,color)
                y+=leading
                line=word
            else:
                line=test
        label(x,y,line,size,TEXT,color)
        if limit and y>limit:
            raise ValueError((y,limit,line))
        return y

    def block(x,y,w,h,color):
        pdf.setFillColor(HexColor(color))
        pdf.rect(x,H-y-h,w,h,stroke=0,fill=1)

    def rule(x,y,u,v,color=GRID,thick=.7):
        pdf.setStrokeColor(HexColor(color))
        pdf.setLineWidth(thick)
        pdf.line(x,H-y,u,H-v)

    def formula(y,expression,size=13,x=W/2):
        # Keep the mathematical type as embedded glyphs in the vector PDF.
        prop=FontProperties(size=size, math_fontfamily='dejavusans')
        width,height,depth,glyphs,rules=math.parse('$'+expression+'$',dpi=72,prop=prop)
        origin=x-width/2
        if origin<L or x+width/2>R:
            raise ValueError((origin,expression))
        baseline=H-y-(height/2-depth)
        pdf.setFillColor(HexColor(INK))
        for font,sz,char,u,v in glyphs:
            key=Path(font.fname).stem
            if key not in pdfmetrics.getRegisteredFontNames():
                pdfmetrics.registerFont(TTFont(key,font.fname))
            pdf.setFont(key,sz)
            pdf.drawString(origin+u,baseline+v,chr(char))
        for u,v,w,h in rules:
            pdf.rect(origin+u,baseline+v,w,h,fill=1,stroke=0)

    def page(i,section,title):
        pdf.bookmarkPage(str(i))
        pdf.addOutlineEntry(title,str(i))
        label(L,35,'METU   /   PHYSICS GRADUATE PROJECT',8,BOLD,MINT)
        label(R,35,'Çağıl Benibol',9,TEXT,GRAY,'right')
        rule(L,47,R,47)
        label(L,77,'0'+str(i)+'    /    '+section,9,BOLD,RUST)
        label(L,113,title,23,TITLE)
        rule(L,792,R,792)
        label(L,811,t('Interactive experiment','Etkileşimli deney'),8.7,BOLD,MINT,url=web)
        label(L+161,811,t('Code and measurements','Kod ve ölçümler'),8.7,BOLD,MINT,url=GIT)
        label(R,811,'0'+str(i)+'    /    05',8.5,MONO,GRAY,'right')

    def heading(y,string):
        label(L,y,string,12,BOLD,MINT)

    def note(y,h,heading,body):
        block(L,y,D,h,SOFT)
        block(L,y,2.4,h,MINT)
        label(L+13,y+20,heading,10,BOLD,MINT)
        para(y+39,body,L+13,D-26,9.7,14,limit=y+h-7)

    def table(y,cols,lines,positions,height=24):
        block(L,y,D,height,INK)
        for j,row in enumerate([cols]+lines):
            for i,(piece,pos) in enumerate(zip(row,positions,strict=True)):
                label(L+pos,y+(j+.64)*height,piece,8.5 if j==0 else 9.5,
                      BOLD if j==0 else MONO,WHITE if j==0 else INK,
                      'left' if i==0 else 'right')
            if j:
                rule(L,y+(j+1)*height,R,y+(j+1)*height)

    page(1,t('RESULTS','SONUÇLAR'),t('A quantum particle in a curved shell',
                                   'Eğri uzayda bir parçacığın enerjisi'))
    para(140,t('How much does the lowest kinetic energy change when I move a particle’s confining walls closer to a black hole? I held the proper distance between the walls fixed and solved the same spatial problem at 40 locations outside the Schwarzschild horizon.',
               'Bir parçacığı sınırlayan iki duvarı kara deliğe yaklaştırdığımda en düşük kinetik enerji ne kadar değişir? Duvarlar arasındaki öz uzaklığı sabit tuttum. Aynı uzaysal problemi Schwarzschild ufkunun dışında 40 farklı konumda çözdüm.'),limit=186)
    heading(209,t('Energy above the flat shell','Düz uzaydaki kabuğa göre enerji artışı'))
    label(L,230,t('ΔE × 10⁶   /   model units, log scale','ΔE × 10⁶   /   model birimi, logaritmik ölçek'),9,TEXT,GRAY)
    rule(L+296,226,L+313,226,MINT,1.8)
    label(L+320,230,t('Exact, N = 16','Kesin, N = 16'),8.8,TEXT,INK)
    pdf.setFillColor(HexColor(RUST))
    pdf.circle(L+406,H-226.5,2.8,stroke=0,fill=1)
    label(L+416,230,t('VQE median','VQE ortancası'),8.8,TEXT,INK)
    a,b=L+32,R-10
    X=lambda x:a+(x-2.2)/7.8*(b-a)
    Y=lambda v:440-188*(np.log10(v)-1)/2
    for value in (10,20,50,100,200,500,1000):
        y=Y(value)
        label(a-7,y+3,str(value),8.5,TEXT,GRAY,'right')
        rule(a,y,b,y)
    for x in (2.2,3,4,5,6,7,8,9,10):
        label(X(x),458,num(x,int(x==2.2)),8.7,TEXT,GRAY,'center')
    label(W/2,477,t('Inner wall radius in units of M','M biriminde iç duvar yarıçapı'),9,BOLD,GRAY,'center')
    prev=None
    for row in data:
        x=X(row['x'])
        y=Y((row['exact']-row['flat'])*1e6)
        if prev is not None:
            rule(*prev,x,y,MINT,1.7)
        prev=(x,y)
    for row in data:
        y=lambda k:Y((row[k]-row['flat'])*1e6)
        x=X(row['x'])
        rule(x,y('p10'),x,y('p90'),RUST,1)
        pdf.setStrokeColor(HexColor(RUST))
        pdf.setFillColor(HexColor(WHITE))
        pdf.setLineWidth(1.45)
        pdf.circle(x,H-y('median'),2.45,stroke=1,fill=1)
    para(501,t('Four-qubit variational quantum eigensolver (VQE) in a local Qiskit simulation. Each point summarizes 32 independent fits with 1,024 shots per circuit. The spread is smaller than the markers. Page 4 shows the individual errors.',
               'Dört kübitli varyasyonel kuantum özdeğer çözücüsünü (VQE) Qiskit ile yerel olarak benzettim. Her nokta devre başına 1.024 ölçümlü 32 bağımsız denemeyi özetliyor. Saçılım simgelerden küçük. Tek tek hataları 4. sayfada gösteriyorum.'),size=9.4,leading=13.6,color=GRAY,limit=536)
    table(548,[t('Inner R/M','İç R/M'),t('Exact E','Kesin E'),t('VQE median E','VQE ortanca E'),t('Exact ΔE × 10⁶','Kesin ΔE × 10⁶')],
          [[num(r['x'],1),num(r['exact'],9),num(r['median'],9),num((r['exact']-r['flat'])*1e6,2)] for r in data if r['x'] in (2.2,3,5,10)],[9,193,338,D-10],22)
    shift=lambda r:r['exact']-r['flat']
    near=pc(100*shift(first)/first['flat'])
    far=pc(100*shift(data[-1])/data[-1]['flat'])
    note(683,88,t('Why the energy rises inward','İçeri doğru enerji neden artıyor?'),
         t(f'The positive 1/R³ term raises the ground energy by {near} above the flat value at the innermost shell and by {far} at the outermost shell. This spatial model describes a confined particle. It excludes rest energy and Hawking radiation.',
           f'Pozitif 1/R³ terimi temel durum enerjisini düz uzaya göre en içteki kabukta {near}, en dıştakinde {far} artırıyor. Bu uzaysal model duvarlar arasındaki parçacığı betimliyor. Durgunluk enerjisini ve Hawking ışımasını içermiyor.'))
    pdf.showPage()

    page(2,t('PHYSICS','FİZİK'),t('From the metric to a matrix','Metrikten matrise'))
    heading(149,t('1    Keep the proper width fixed','1    Öz genişliği sabit tut'))
    para(171,t('I use G = c = ℏ = 1, central mass M = 5 and particle mass m = 1. A sphere of areal radius R has area 4πR². On a constant Schwarzschild time slice the radial distance s satisfies',
               'G = c = ℏ = 1 birimlerinde merkez kütlesini M = 5, parçacığın kütlesini m = 1 aldım. Alansal yarıçapı R olan kürenin alanı 4πR². Schwarzschild zamanı sabit bir kesitte radyal öz uzaklık s şu bağıntıyı sağlar.'),limit=204)
    formula(235,r'ds=\dfrac{dR}{\sqrt{1-2M/R}},\qquad R(0)=xM,\quad R(L)=R_{\rm out},\quad L=4M')
    para(277,t('I vary x from 2.2 to 10 in steps of 0.2. Both walls lie outside R = 2M. Holding L fixed removes the obvious change of energy that would come from resizing a box in flat space.',
               'x değerini 2,2 ile 10 arasında 0,2 adımlarla değiştiriyorum. İki duvar da R = 2M yüzeyinin dışında. L sabit kalınca düz uzaydaki bir kutunun boyunu değiştirmenin getireceği enerji farkını elemiş oluyorum.'),limit=312)
    heading(343,t('2    Reduce the spatial kinetic operator','2    Uzaysal kinetik enerji operatörünü indirge'))
    para(365,t('I choose the Laplace–Beltrami kinetic energy of a nonrelativistic, spinless test particle. For angular momentum ℓ = 0, writing the wavefunction as u(s)Y₀₀/R removes the radial volume weight.',
               'Spinsiz, göreli olmayan bir deneme parçacığı için Laplace–Beltrami kinetik enerjisini seçtim. ℓ = 0 durumunda dalga fonksiyonunu u(s)Y₀₀/R biçiminde yazınca radyal hacim ağırlığı sadeleşiyor.'),limit=396)
    formula(423,r'H_\Sigma=-\dfrac{1}{2mR^2}\dfrac{d}{ds}\left(R^2\dfrac{d}{ds}\right),\qquad R^{\prime\prime}=\dfrac{M}{R^2}')
    formula(480,r'H_u=\dfrac{1}{2m}\left[-\dfrac{d^2}{ds^2}+\dfrac{R^{\prime\prime}}{R}\right]=\dfrac{1}{2m}\left[-\dfrac{d^2}{ds^2}+\dfrac{M}{R^3}\right],\quad u(0)=u(L)=0')
    heading(536,t('3    Place 16 points between the walls','3    Duvarların arasına 16 nokta yerleştir'))
    para(558,t('I use centered differences on a uniform grid in s. I obtain each radius Rⱼ = R(jh) by inverting the distance integral. The smallest eigenvalue of the resulting tridiagonal matrix gives my reference energy.',
               's boyunca eşit aralıklı ızgarada merkezi fark alıyorum. Öz uzaklık integralini tersine çevirip Rⱼ = R(jh) değerlerini elde ediyorum. Üç köşegenli matrisin en küçük özdeğeri referans enerjimi veriyor.'),limit=590)
    formula(617,r'h=\dfrac{L}{N+1},\qquad H_{jj}=\dfrac{1}{mh^2}+\dfrac{M}{2mR_j^3},\qquad H_{j,j+1}=-\dfrac{1}{2mh^2}')
    formula(666,r'E_{{\rm flat},N}=\dfrac{2}{mh^2}\sin^2\!\dfrac{\pi}{2(N+1)},\qquad \Delta E_N=E_{0,N}-E_{{\rm flat},N}')
    note(706,68,t('What the walls change','Duvarların etkisi'),
         t('The walls give a discrete spectrum. The result depends on their separation and on the chosen spatial operator. A distant observer’s relativistic particle energy is a separate observable.',
           'Duvarlar ayrık bir spektrum verir. Sonuç, duvar aralığına ve seçilen uzaysal operatöre bağlıdır. Uzaktaki bir gözlemcinin tanımladığı göreli parçacık enerjisi ayrı bir gözlenebilirdir.'))
    pdf.showPage()

    runs=load('runs.csv')
    example=next(r for r in runs if r['x']==2.2 and r['shots']==1024 and r['seed']==0)
    page(3,t('CIRCUIT','DEVRE'),t('One angle, four batches','Tek açı, dört ölçüm grubu'))
    heading(149,t('4    Prepare two sine modes','4    İki sinüs modunu hazırla'))
    para(171,t('The flat problem has sine eigenmodes. I mix the lowest two with a rotation about y on qubit 0, then apply the discrete sine transform S to all four qubits. Its columns vanish at the walls when extended to j = 0 and j = N + 1.',
               'Düz uzaydaki kutunun özmodları sinüs fonksiyonları. İlk ikisini 0. kübitte y ekseni etrafında bir dönüşle karıştırıyorum. Dört kübite ayrık sinüs dönüşümü S uygulanınca konum bazına geçiyorum. Modlar j = 0 ve j = N + 1 duvarlarında sıfır oluyor.'),limit=205)
    formula(235,r'S_{jk}=\sqrt{\dfrac{2}{N+1}}\sin\dfrac{\pi jk}{N+1},\qquad u_j(\theta)=S_{j1}\cos\dfrac{\theta}{2}+S_{j2}\sin\dfrac{\theta}{2}')
    heading(284,t('5    Sample the geometry','5    Geometri terimini ölç'))
    para(306,t('I draw B samples with NumPy from the Qiskit 2.x statevector’s position probabilities. Bit string j − 1 occurs nⱼ times. The flat energies λₖ follow from the formula on page 2 with π replaced by kπ. This lets me calculate the kinetic part exactly for each trial.',
               'Qiskit 2.x ile durum vektörünü bulup NumPy ile konum olasılıklarından B örnek çekiyorum. j − 1 sonucu nⱼ kez çıkıyor. Düz uzay enerjilerini (λₖ) bulmak için 2. sayfadaki formülde π yerine kπ yazıyorum. Böylece her açıda kinetik kısmı tam hesaplıyorum.'),limit=342)
    formula(375,r'\widehat E(\theta)=\lambda_1\cos^2\dfrac{\theta}{2}+\lambda_2\sin^2\dfrac{\theta}{2}+\dfrac{1}{B}\sum_{j=1}^N n_j\,\dfrac{M}{2mR_j^3}')
    heading(424,t('6    Find the angle with Rotosolve, then measure again','6    Rotosolve ile açıyı bul ve yeniden ölç'))
    para(446,t('The expected energy is C + a cos θ + b sin θ. From three sampled energies at 0 and ±π/2 I infer the angle that minimizes this sinusoid. I report a fourth, independent batch at that angle. The matrix eigenvalue enters only when I check the answer.',
               'Beklenen enerji C + a cos θ + b sin θ biçiminde. 0 ve ±π/2 açılarında üç ölçüm grubuyla bu eğriyi en aza indiren açıyı kestiriyorum. Sonucu o açıda bağımsız bir dördüncü gruptan alıyorum. Matrisin özdeğerini en sonda karşılaştırma için kullanıyorum.'),limit=481)
    formula(510,r'a=\widehat E_0-\dfrac{\widehat E_++\widehat E_-}{2},\qquad b=\dfrac{\widehat E_+-\widehat E_-}{2},\qquad \theta_*=\mathrm{atan2}(-b,-a)',12.5)
    heading(558,t('One readout at x = 2.2','x = 2,2 için tek bir okuma'))
    label(R,558,'B = 1024    /    seed = 0',9,MONO,GRAY,'right')
    a=L+30
    step=(R-a)/16
    for v in (0,40,80,120):
        y=691-v*.9
        rule(a,y,R,y)
        label(a-8,y+3,str(v),8.5,TEXT,GRAY,'right')
    for i in range(16):
        h=.9*example['c'+str(i)]
        x=a+(i+.5)*step
        block(x-9,691-h,18,h,MINT)
        label(x,707,str(i+1),8.5,TEXT,GRAY,'center')
    angle=num(example['theta'],6)
    energy=num(example['energy'],9)
    para(735,t(f'Counts by site j, from the inner wall outward. With θ = {angle} rad, this fit gave E = {energy}. The file runs.csv stores all 16 counts for each of the 3,840 fits.',
               f'İç duvardan dışarıya doğru her j konumundaki sayımlar. θ = {angle} radyan için E = {energy} buldum. Her biri 16 sayım değeri içeren 3.840 denemenin hepsi runs.csv dosyasında.'),size=9.6,leading=14,color=GRAY,limit=768)
    pdf.showPage()

    page(4,t('UNCERTAINTY','BELİRSİZLİK'),t('How close is the fit?','Sonuç ne kadar yakın?'))
    heading(148,t('7    Compare all 32 repeats at x = 2.2','7    x = 2,2 için 32 denemenin hepsini karşılaştır'))
    exact=first['exact']
    label(L,172,t('Residual × 10⁶   /   sampled energy minus matrix minimum',
                  'Fark × 10⁶   /   ölçülen enerji eksi matrisin en küçük özdeğeri'),9,TEXT,GRAY)
    a=L+55
    X=lambda v:a+(v+30)/70*(R-a-7)
    for v in range(-30,41,10):
        rule(X(v),189,X(v),316,MINT if v==0 else GRID,1 if v==0 else .6)
        label(X(v),331,str(v),8.5,TEXT,GRAY,'center')
    subset=[d for d in rows if d['x']==2.2]
    for i,row in enumerate(subset):
        y=210+i*42
        label(L,y+3,str(int(row['shots'])),9,BOLD,INK)
        energies=[(r['energy']-exact)*1e6 for r in runs if r['x']==2.2 and r['shots']==row['shots']]
        assert len(energies)==32
        pdf.setFillColor(HexColor(RUST))
        for index,e in enumerate(energies):
            pdf.circle(X(e),H-y+(index%7-3)*3.3,1.9,stroke=0,fill=1)
    para(353,t('Each dot is one fit. I offset the dots vertically for visibility. B is the shot count per circuit. The table gives raw energies, the root mean square error against the matrix and the number of estimates below its minimum.',
               'Her nokta bir deneme. Üst üste binmeyi azaltmak için noktaları düşeyde kaydırdım. B devre başına ölçüm sayısı. Tabloda enerjiler, matrise göre karekök ortalama kare hata (RMSE) ve matrisin minimumunun altındaki sonuçların sayısı var.'),size=9.45,leading=13.5,color=GRAY,limit=381)
    table(396,['B','P10',t('Median','Ortanca'),'P90','RMSE × 10⁶',t('Below','Altta')],
          [[str(int(d['shots'])),*[num(d[k],8) for k in ('p10','median','p90')],num(d['rmse']*1e6,2),str(int(d['below']))+'/32'] for d in subset],[8,129,220,311,421,D-9],22)
    gap=num((first['ideal']-exact)*1e8,2)
    raw=num(abs(first['refined']-exact)*1e5,3)
    corrected=num(abs(first['refined']-flat(512)-shift(first))*1e8,3)
    heading(514,t('What limits the accuracy?','Doğruluğu ne sınırlıyor?'))
    para(538,t(f'At the best noiseless angle the two-mode energy exceeds the 16-site minimum by {gap} × 10⁻⁸. The variational bound applies to the expectation. A finite sample may fall below it. P10 and P90 mark the 10th and 90th percentiles over the 32 runs.',
               f'Örnekleme olmadan en iyi iki modlu enerji, 16 noktalı matrisin minimumunu {gap} × 10⁻⁸ kadar aşıyor. Varyasyonel sınır beklenen değer için geçerli. Sonlu örneklem bunun altına inebilir. P10 ve P90 denemelerden hesaplanan 10. ve 90. yüzdeliklerdir.'),limit=585)
    para(609,t(f'Going from 16 to 512 sites shifts the minimum by {raw} × 10⁻⁵. Subtracting each grid’s own flat energy reduces the discrepancy about 950-fold to {corrected} × 10⁻⁸. The finer grid still approximates the continuum.',
               f'16 noktadan 512 noktaya geçince matrisin minimumu {raw} × 10⁻⁵ değişiyor. Her ızgaranın kendi düz uzay enerjisini çıkarınca fark yaklaşık 950 kat küçülerek {corrected} × 10⁻⁸ oluyor. Daha sık ızgara da sayısal bir yaklaşım.'),limit=656)
    pos=num(first['position_se']*1e6,2)
    paul=num(first['pauli_se'],4)
    note(675,99,t('Cost of the last measurement','Son ölçümün maliyeti'),
         t(f'At the ideal angle and B = 1024, the predicted standard error is {pos} × 10⁻⁶ for position sampling and {paul} for ungrouped Pauli terms with optimal fractional allocation. This comparison excludes training and circuit costs. I simulated the dense transform locally. Even the two-mode fit is easy to solve classically. No hardware run or speedup is implied.',
           f'İdeal açıda ve B = 1024 için beklenen standart hata konum ölçümünde {pos} × 10⁻⁶. Ölçümleri gruplanmamış Pauli terimlerine en iyi kesirli oranlarda dağıtınca {paul}. Eğitim ve devre maliyeti bu kıyasa dahil değil. Yoğun matrisi yerel olarak benzettim. İki modlu problem klasik olarak da kolayca çözülür. Veriler gerçek cihazdan gelmiyor ve hızlanma göstermiyor.'))
    pdf.showPage()

    page(5,t('CONTROL AND REPRODUCTION','KONTROL VE TEKRAR'),
         t('When one fit is enough','Tek deneme ne zaman yeterli?'))
    heading(149,t('8    Check a separate, commuting model','8    Ayrı bir modelle yöntemi sına'))
    para(171,t('Here r is a scale parameter in model units. The Pauli terms in K commute and share the X basis. A positive scale changes each eigenvalue by the same factor and leaves the eigenvectors fixed.',
               'Burada r bir ölçek parametresi. K içindeki Pauli terimlerinin hepsi X bazında köşegen. Pozitif bir ölçek, özdeğerleri aynı oranda değiştirirken özvektörleri sabit bırakıyor.'),limit=205)
    formula(230,r'H(r)=s(r)K,\qquad s(r)=\dfrac{1}{2}\left(1+\dfrac{M}{2r}\right)^{1/4},\qquad E_0(r)=s(r)\,\dfrac{\pi}{16}')
    formula(278,r'K=\dfrac{\pi}{32}\left[9I+X_3+3X_2+3X_1+2X_0+2\sum_{j=0}^2 X_jX_{j+1}\right]',12.5)
    label(L,322,t('Absolute relative error (%)   /   one independent Rotosolve fit per r',
                  'Mutlak bağıl hata (%)   /   her r için bağımsız bir Rotosolve denemesi'),9.1,BOLD,GRAY)
    a=L+23
    step=(R-a)/len(ctl)
    for v in range(0,17,4):
        y=435-6*v
        rule(a,y,R,y)
        label(a-7,y+3,str(v),8.5,TEXT,GRAY,'right')
    for i,r in enumerate(ctl):
        h=6*r['relative_pct']
        x=a+(i+.5)*step
        block(x-3.6,435-h,7.2,h,RUST)
        if i in (0,38) or (i+1)%5==0:
            label(x,451,num(r['r'],1),8.5,TEXT,GRAY,'center')
    p=pc(np.mean([r['relative_pct'] for r in ctl]))
    q=pc(100*(ctl[0]['roto_mean']/ctl[0]['exact']-1))
    para(480,t(f'Separate fits at 39 radii gave a mean absolute relative error of {p}. I then fit K once per repeat and rescaled. Across 32 paired repeats, one Rotosolve sweep gave a mean excess of {q}. Testing just ±π/2 for each rotation reached the exact energy to roundoff in all 32 repeats.',
               f'39 yarıçapta bağımsız denemelerin ortalama mutlak bağıl hatası {p} çıktı. Sonra her tekrarda K için tek çözüm alıp ölçekledim. 32 eşleştirilmiş tekrarda bir Rotosolve turu ortalamada {q} yüksek çıktı. Her dönüşte yalnız ±π/2 açılarını sınayınca 32 tekrarda da yuvarlama payıyla tam enerjiye ulaştım.'),size=10,leading=14.5,limit=528)
    para(548,t('In this model each angle enters through its sine alone. The shortcut costs 9,216 shots per curve with B = 1024. Points on a reused curve share the same estimate. In the shell, changing x reshapes the diagonal and I fit each location independently.',
               'Bu modelde her açının yalnızca sinüsü önemli. B = 1024 için eğrinin tamamına 9.216 ölçüm yetiyor. Eğrideki noktalar aynı kestirime dayanıyor. Kabukta ise x değişince köşegenin biçimi değişiyor. Her konumda yeniden çözüm arıyorum.'),size=9.6,leading=14,color=GRAY,limit=581)
    heading(612,t('9    Reproduce the figures','9    Grafikleri yeniden üret'))
    labnote=t('walkthrough.ipynb','walkthrough.tr.ipynb')
    para(634,t(f'Use a fresh Python 3.12 environment in lab/. The commands rebuild the local CSVs and both PDFs. Open {labnote} to inspect the steps.',
               f'lab/ dizininde yeni bir Python 3.12 ortamı kullan. Komutlar yerel CSV ve PDF dosyalarını yeniden oluşturur. Adımlar için {labnote} defterini aç.'),size=9.6,leading=14,limit=650)
    block(L,663,D,73,SOFT)
    for i,cmd in enumerate(('python -m pip install -r requirements.txt','python experiment.py --out .','python control.py --out control.csv','python report.py')):
        label(L+14,679+i*15,cmd,9.5,MONO,INK)
    label(L,760,t('Methods','Yöntemler'),8.5,BOLD,GRAY)
    label(L+75,760,'Peruzzo et al. · VQE (2014)',8.5,BOLD,MINT,url='https://arxiv.org/abs/1304.3061')
    label(L+255,760,'Ostaszewski et al. · Rotosolve (2021)',8.5,BOLD,MINT,url='https://arxiv.org/abs/1905.09692')
    label(L,778,t('Control','Kontrol'),8.5,BOLD,GRAY)
    label(L+75,778,t('Dhaulakhandi & Behera · arXiv:2112.15508 · Eq. 5 normalization',
                    'Dhaulakhandi ve Behera · arXiv:2112.15508 · Denklem 5 normalizasyonu'),
          8.5,BOLD,MINT,url='https://arxiv.org/abs/2112.15508')
    pdf.showPage()
    pdf.save()


if __name__ == '__main__':
    report(False)
    report(True)
