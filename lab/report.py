# SPDX-License-Identifier: AGPL-3.0-only
"""Typeset both reports from the local data. Run python report.py after the scan.

Use lab/requirements.txt. No network or system fonts.
"""
import csv
from pathlib import Path
import sys

import matplotlib as mpl
import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.mathtext import MathTextParser
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

if __package__:
    from .experiment import kinetic, matrix, potential, sine
else:
    from experiment import kinetic, matrix, potential, sine
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from further.source_bands import records, peak_hz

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


def audit(rows, point):
    """Split the errors after the fit, without feeding an eigenvalue to VQE.

    The full 16-site solver, the 2-mode solver, and readout at the fitted
    angle answer distinct questions. All RMS values are across the same runs.
    """
    group = [r for r in rows if (r['x'], r['shots']) == (point['x'], point['shots'])]
    assert len(group) == point['repeats'] == 32
    assert sorted(r['seed'] for r in group) == list(range(32))
    for r in group:
        for prefix in 'zpmc':
            assert sum(r[prefix + str(i)] for i in range(16)) == point['shots']
    states = sine()[:, :2]
    two = states.T @ matrix(point['x']) @ states
    angles = np.array([r['theta'] for r in group])
    samples = np.array([r['energy'] for r in group])
    coeffs = np.stack([np.cos(angles / 2), np.sin(angles / 2)], axis=1)
    means = np.sum((coeffs @ two) * coeffs, axis=1)
    eigenvalues, vectors = np.linalg.eigh(two)
    best = eigenvalues[0]
    # Proper distance from the inner wall, on the same L=20 grid as the fit.
    s = np.arange(1, 17) * 20 / 17
    centroid = s @ (states @ vectors[:, 0])**2
    readout = samples - means
    training = means - best
    bias = best - point['exact']
    np.testing.assert_allclose(readout + training + bias, samples - point['exact'], atol=1e-14)
    np.testing.assert_allclose(best, point['ideal'], atol=1e-14)
    np.testing.assert_allclose(np.percentile(samples, [10, 50, 90]),
                               [point[k] for k in ('p10', 'median', 'p90')], atol=1e-14)
    rms = lambda values: np.sqrt(np.mean(values**2))
    return rms(readout), rms(training), bias, two[0, 0] - best, centroid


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
    aer=load('measured-summary.csv')
    counts=load('measured.csv')
    default=next(r for r in aer if r['x']==2.2 and r['shots']==4096)
    readout,training,bias,gain,centroid=audit(counts,default)
    assert len(data)==40 and len(ctl)==39
    pdf=Canvas(str(ROOT/t('report.pdf','report.tr.pdf')),pagesize=A4,
               invariant=1,pageCompression=1)
    pdf.setAuthor('Çağıl Benibol')
    pdf.setTitle(t('Ground-state energy in a Schwarzschild shell',
                   'Schwarzschild geometrisinde temel durum enerjisi'))
    web=WEB+t('','tr.html')
    numpy_url=web+'?backend=numpy&s=1024#results'
    aer_url=web+'?backend=aer&s=4096#results'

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
        top = 26 if i == 1 else 35
        label(L,top,t('VQE   /   SCHWARZSCHILD SHELL','VQE   /   SCHWARZSCHILD KABUĞU'),8,BOLD,MINT)
        label(R,top,'Çağıl Benibol',9,TEXT,GRAY,'right')
        if i == 1:
            label(L,42,t('I graduated from Middle East Technical University (METU) in 2022 with this PHYS 400 project.',
                         '2022’de bu PHYS 400 projesiyle Orta Doğu Teknik Üniversitesi (ODTÜ) Fizik Bölümünden mezun oldum.'),
                  9,TEXT,GRAY)
            label(L,55,t('I’m now pursuing an MSc in Physics at the University of Cologne and continuing this work.',
                         'Şimdi Köln Üniversitesi Fizik Bölümünde yüksek lisans yapıyorum. Projeyi geliştirmeyi sürdürüyorum.'),
                  9,TEXT,GRAY)
        rule(L,64 if i == 1 else 47,R,64 if i == 1 else 47)
        label(L,81 if i == 1 else 77,'0'+str(i)+'    /    '+section,9,BOLD,RUST)
        label(L,113,title,23,TITLE)
        rule(L,792,R,792)
        label(L,811,'NumPy · 1024 ↗',8.7,BOLD,MINT,url=numpy_url)
        label(L+112,811,'Aer · 4096 ↗',8.7,BOLD,MINT,url=aer_url)
        label(L+210,811,t('Code and measurements ↗','Kod ve ölçümler ↗'),8.7,BOLD,MINT,url=GIT)
        label(R,811,'0'+str(i)+'    /    08',8.5,MONO,GRAY,'right')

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
    para(501,t('Each point summarizes 32 four-qubit variational quantum eigensolver (VQE) fits. Here NumPy draws 1,024 samples per circuit from Qiskit probabilities. Page 4 resolves the errors. Pages 5–6 compare measured Aer circuits and explain what the fits tell us.',
               'Her nokta dört kübitli varyasyonel kuantum özdeğer çözücüsünün (VQE) 32 denemesini özetliyor. Burada NumPy ile Qiskit olasılıklarından devre başına 1.024 örnek çektim. Hatalar 4. sayfada. Aer devrelerinin ölçümlerini ve sonuçları 5. ve 6. sayfalarda ele aldım.'),size=9.4,leading=13.6,color=GRAY,limit=536)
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
    page(3,t('CIRCUIT   ·   NumPy','DEVRE   ·   NumPy'),t('One angle, four batches','Tek açı, dört ölçüm grubu'))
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

    page(4,t('UNCERTAINTY   ·   NumPy','BELİRSİZLİK   ·   NumPy'),t('How close is the fit?','Sonuç ne kadar yakın?'))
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

    page(5,t('SIMULATOR CHECK   ·   Aer','BENZETİM KONTROLÜ   ·   Aer'),
         t('Where do the counts come from?','Sayımlar nereden geliyor?'))
    heading(148,t('8    Run the four circuits with explicit measurements',
                  '8    Dört devreyi ölçüm kapılarıyla çalıştır'))
    para(171,t('I added measure_all() after the sine transform and repeated the scan in Qiskit AerSimulator. I used three batches to fit the angle and one for the final energy. At 4,096 shots per batch each fit costs 16,384 shots. Both simulations use ideal gates on a local CPU.',
               'Sinüs dönüşümünden sonra measure_all() ekleyip taramayı Qiskit AerSimulator ile tekrarladım. Açıyı üç gruptan, enerjiyi dördüncüden buldum. Grup başına 4.096 ölçümle bir deneme 16.384 ölçüm gerektiriyor. İki benzetimde de yerel işlemcide ideal kapılar kullandım.'),size=10,leading=14,limit=216)
    sample=next(r for r in counts if r['x']==2.2 and r['shots']==4096 and r['seed']==0)
    angle=sample['theta']
    kinetic_value=kinetic(angle)
    geometric_value=potential(sample['x']) @ [sample['c'+str(i)] for i in range(16)] / sample['shots']
    np.testing.assert_allclose(kinetic_value+geometric_value,sample['energy'],atol=1e-14)
    expected=sample['shots']*(sine()[:,:2] @ [np.cos(angle/2),np.sin(angle/2)])**2
    label(L,239,t('Aer final counts   /   x = 2.2, B = 4096, repeat 0',
                  'Aer son sayımları   /   x = 2,2, B = 4096, tekrar 0'),9.3,BOLD,MINT)
    rule(R-115,235,R-101,235,RUST,1.8)
    label(R-94,239,t('Expected counts','Beklenen sayım'),9.3,TEXT,INK)
    a=L+28
    step=(R-a)/16
    for v in (0,150,300,450):
        y=376-v*.225
        rule(a,y,R,y)
        label(a-8,y+3,str(v),8.5,TEXT,GRAY,'right')
    for i,mu in enumerate(expected):
        h=.225*sample['c'+str(i)]
        x=a+(i+.5)*step
        block(x-8,376-h,16,h,MINT)
        y=376-.225*mu
        rule(x-11,y,x+11,y,RUST,2.1)
        label(x,392,str(i+1),8.5,TEXT,GRAY,'center')
    angle=num(angle,6)
    energy=num(sample['energy'],9)
    para(416,t(f'For θ = {angle} rad I estimated E = {energy}. The bars give the counts at each site j. Orange marks show the prediction B × |uⱼ|² at that angle. In measured.csv the prefixes z, p, m and c identify the three probes and the final counts.',
               f'θ = {angle} radyanda E = {energy} buldum. Sütunlar her j konumundaki sayımı, turuncu çizgiler beklenen B × |uⱼ|² değerlerini gösteriyor. measured.csv dosyasında z, p, m ilk üç grubun, c son grubun sütunlarını işaretliyor.'),size=9.4,leading=13.5,color=GRAY,limit=445)
    heading(478,t('Compare at the same shot count','Aynı sayıda ölçümle karşılaştır'))
    label(L,498,t('32 fits per row at x = 2.2   /   matrix minimum = ','Her satırda 32 deneme, x = 2,2   /   matrisin minimumu = ')+num(exact,9),9.2,TEXT,GRAY)
    matched=[(name,next(r for r in source if r['x']==2.2 and r['shots']==b))
             for b in (1024,4096) for name,source in (('NumPy',rows),('Aer',aer))]
    table(512,[t('Sampler','Yöntem'),'B','P10',t('Median','Ortanca'),'P90','RMSE × 10⁶'],
          [[name,str(int(d['shots'])),*[num(d[k],9) for k in ('p10','median','p90')],num(d['rmse']*1e6,2)]
           for name,d in matched],[9,104,202,303,402,D-10],22)
    delta=num(1e6*abs(default['median']-matched[2][1]['median']),2)
    total=num(default['position_se']*1e6,2)
    para(651,t(f'At B = 4096 the medians differ by {delta} × 10⁻⁶. For scale, the expected standard error of one readout at the ideal angle is {total} × 10⁻⁶. At any given angle both methods sample the same probabilities. Differences over 32 repeats are consistent with sampling fluctuations.',
               f'B = 4096 için ortancalar arasındaki fark {delta} × 10⁻⁶. İdeal açıda tek okumanın beklenen standart hatası {total} × 10⁻⁶. İki yöntem de verilen bir açıda aynı olasılıklardan örnek çekiyor. 32 tekrarda görülen farklar örnekleme dalgalanmalarıyla uyumlu.'),size=10,leading=14,limit=695)
    label(L,724,t('Reconstruct repeat 0   /   kinetic energy + sampled geometric term',
                  'İlk denemenin hesabı   /   kinetik enerji + sayımlardan bulunan geometri terimi'),10,BOLD,MINT)
    formula(754,r'\widehat E = '+num(kinetic_value,10)+r' + '+num(geometric_value,10)+r' \simeq '+energy,12.5)
    pdf.showPage()

    page(6,t('DISCUSSION   ·   Aer','TARTIŞMA   ·   Aer'),
         t('What did the optimizer gain?','Optimizasyon ne kazandırdı?'))
    heading(148,t('9    Compare the improvement with the uncertainty',
                  '9    Enerjideki düşüşü belirsizlikle karşılaştır'))
    gain_fraction=pc(100*gain/(gain+bias),1)
    extent=num(1e6*shift(first),1)
    profit=num(1e6*gain,2)
    para(172,t(f'At x = 2.2 the geometric shift is {extent} × 10⁻⁶. Adding the second sine mode moves the mean position outward from s = 10 to {num(centroid)}. The optimal energy falls by {profit} × 10⁻⁶, capturing {gain_fraction} of the possible improvement over the first mode on this grid.',
               f'x = 2,2 için geometrik kayma {extent} × 10⁻⁶. İkinci sinüs modunu eklediğimde ortalama konum dışarıya, s = 10’dan {num(centroid)}’e kayıyor. En düşük enerji {profit} × 10⁻⁶ azalıyor. Bu, ilk moda göre ızgarada mümkün olan iyileşmenin {gain_fraction}’una karşılık geliyor.'),limit=219)
    heading(247,t('Which part of a run contributes the error?','Hata hangi aşamadan geliyor?'))
    para(270,t('After each Aer run I computed the exact expectation E(θ) at the fitted angle. I also diagonalized the two-mode matrix to get its best possible energy E₂. This splits a measured residual into three terms.',
               'Her Aer denemesinden sonra bulunan açıda tam beklenen değeri E(θ) hesapladım. İki modlu matrisi köşegenleştirerek bu uzaydaki en düşük enerji E₂ değerini buldum. Böylece ölçümün referanstan farkını üç terime ayırdım.'),limit=303)
    formula(333,r'\widehat E-E_{0,16}=[\widehat E-E(\theta)]+[E(\theta)-E_2]+[E_2-E_{0,16}]',13.5)
    label(L,370,t('Magnitude in model units   /   logarithmic scale, x = 2.2, B = 4096',
                  'Model biriminde büyüklük   /   logaritmik ölçek, x = 2,2, B = 4096'),9.2,BOLD,GRAY)
    left,right=L+151,R-79
    X=lambda v:left+(np.log10(v)+10)*(right-left)/7
    sup=str.maketrans('0123456789-','⁰¹²³⁴⁵⁶⁷⁸⁹⁻')
    for power in range(-10,-2):
        x=X(10.**power)
        rule(x,387,x,526)
        label(x,543,'10'+str(power).translate(sup),8.5,TEXT,GRAY,'center')
    items=[(t('Readout RMS','Son ölçüm RMS'),readout,RUST),
           (t('Angle fit RMS','Açı kestirimi RMS'),training,RUST),
           (t('Two-mode bias','İki modla sınırlama'),bias,RUST),
           (t('Gain over mode 1','İlk moda göre kazanç'),gain,MINT),
           (t('Geometric shift','Geometrik kayma'),shift(first),MINT)]
    for i,(name,value,color) in enumerate(items):
        y=399+i*28
        label(L,y+3,name,9.3,TEXT,INK)
        x=X(value)
        rule(left,y,x,y,color,1.8)
        pdf.setFillColor(HexColor(color))
        pdf.circle(x,H-y,3.35,fill=1,stroke=0)
        power=int(np.floor(np.log10(value)))
        label(R,y+3,num(value/10**power,2)+' × 10'+str(power).translate(sup),9.5,BOLD,color,'right')
    para(567,t('The orange rows follow the equation in order. RMS is the root mean square across 32 runs. The third term is constant. The magnitudes do not add directly. The green rows give the sizes of the two effects I want to resolve.',
               'Turuncu satırlar denklemdeki sırayı izliyor. RMS, 32 denemede karelerin ortalamasının karekökü. Üçüncü terim sabit. Bu büyüklükler doğrudan toplanamaz. Yeşil satırlar ayırt etmek istediğim iki etkinin büyüklüğünü gösteriyor.'),size=9.4,leading=13.5,color=GRAY,limit=598)
    para(626,t('One readout resolves the geometric shift easily. Its typical error exceeds the entire gain from the second mode. For that smaller effect I would spend additional shots at the final angle before adding more trial parameters.',
               'Tek okumada geometrik kayma açıkça seçiliyor. Son ölçümdeki tipik hata, ikinci modun sağladığı kazancı aşıyor. Bu küçük farkı görmek için yeni parametreler eklemeden önce son açıdaki ölçüm sayısını artırırdım.'),limit=662)
    note(687,86,t('What this energy describes','Fiziksel yorumun sınırı'),
         t('The energy belongs to a standing wave in a box of fixed proper width. Each point describes a different stationary box. The model omits infall and radiation. The energy trend alone tells us nothing about a breakdown of quantum mechanics near the horizon.',
           'Enerji, öz genişliği sabit bir kutudaki duran dalgaya ait. Her nokta farklı konumda duran bir kutuyu temsil ediyor. Serbest düşüş ve ışıma bu modelin dışında. Eğriden ufuk yakınında kuantum mekaniğinin geçerliliğini yitirdiği sonucu çıkarılamaz.'))
    pdf.showPage()

    page(7,t('CONTROL AND REPRODUCTION','KONTROL VE TEKRAR'),
         t('When one fit is enough','Tek deneme ne zaman yeterli?'))
    heading(149,t('10    Check a separate, commuting model','10    Ayrı bir modelle yöntemi sına'))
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
    heading(612,t('11    Reproduce the figures','11    Grafikleri yeniden üret'))
    labnote=t('walkthrough.ipynb','walkthrough.tr.ipynb')
    para(634,t(f'Use a fresh Python 3.12 environment in lab/. The commands rebuild the local CSVs and both PDFs. Open {labnote} to inspect the steps.',
               f'lab/ dizininde yeni bir Python 3.12 ortamı kullan. Komutlar yerel CSV ve PDF dosyalarını yeniden oluşturur. Adımlar için {labnote} defterini aç.'),size=9.6,leading=14,limit=650)
    block(L,661,D,80,SOFT)
    for i,cmd in enumerate(('python -m pip install -r requirements.txt','python experiment.py --out .',
                            'python measured.py --out .','python control.py --out control.csv','python report.py')):
        label(L+14,675+i*14,cmd,9.5,MONO,INK)
    label(L,760,t('Methods','Yöntemler'),8.5,BOLD,GRAY)
    label(L+75,760,'Peruzzo et al. · VQE (2014)',8.5,BOLD,MINT,url='https://arxiv.org/abs/1304.3061')
    label(L+255,760,'Ostaszewski et al. · Rotosolve (2021)',8.5,BOLD,MINT,url='https://arxiv.org/abs/1905.09692')
    label(L,778,t('Control','Kontrol'),8.5,BOLD,GRAY)
    label(L+75,778,t('Dhaulakhandi & Behera · arXiv:2112.15508 · Eq. 5 normalization',
                    'Dhaulakhandi ve Behera · arXiv:2112.15508 · Denklem 5 normalizasyonu'),
          8.5,BOLD,MINT,url='https://arxiv.org/abs/2112.15508')
    pdf.showPage()

    page(8,t('RADIO AND MILLIMETRE OBSERVATIONS','RADYO VE MİLİMETRE GÖZLEMLERİ'),
         t('Do the bands reach the Hawking peak?', 'Hawking tepesi gözlem bandında mı?'))
    para(139,t('As mass increases, the rest energy Mc² grows. The Hawking temperature and the peak frequency of the photon number spectrum both fall as 1/M. I use a nonrotating black hole in vacuum for each mass. The shell calculation on pages 1–6 does not set this frequency.',
               'Kütle arttıkça durgunluk enerjisi Mc² artar. Hawking sıcaklığı ve foton sayısı spektrumunun tepe frekansı ise 1/M ile azalır. Her kütle için boşlukta dönmeyen bir kara delik varsaydım. İlk altı sayfadaki kabuk hesabı bu frekansı belirlemiyor.'),size=10,leading=14,limit=169)
    formula(193,r'\nu_* \simeq \dfrac{0.228\, c^3}{2\pi GM},\qquad E_{\gamma,*}=h\nu_*,\qquad \nu_* (10\,M_\odot) \simeq 737\ \mathrm{Hz}',12)
    catalog={row['id']:row for row in records()}
    observations=[catalog[k] for k in ('v404_486','cyg_221','gaia_15','sgr_220','m87_230')]
    v404,cyg,gaia,sgr,m87=observations
    demo=dict(name='10 M☉',mass_solar=10.,peak_hz=peak_hz(10))
    systems=[v404,demo,cyg,gaia,sgr,m87]

    def peak_marker(x,y):
        pdf.setFillColor(HexColor(RUST))
        pdf.circle(x,H-y,3.55,stroke=0,fill=1)

    def band_marker(x,y):
        block(x-3.3,y-3.3,6.6,6.6,MINT)

    label(L,231,t('Frequency in Hz · log scale','Frekans (Hz) · log ölçek'),9,BOLD,GRAY)
    peak_marker(L+165,228)
    label(L+174,231,t('Model peak','Model tepesi'),9,TEXT,INK)
    band_marker(L+265,228)
    label(L+274,231,t('Observing frequency','Gözlem frekansı'),9,TEXT,INK)
    label(R,231,t('Band / peak','Bant / tepe'),9,BOLD,GRAY,'right')
    left,right=L+87,R-97
    X=lambda nu:left+(np.log10(nu)+6)*(right-left)/18
    for power in range(-6,13,3):
        x=X(10.**power)
        rule(x,247,x,352)
        label(x,366,'10'+str(power).translate(sup),8.6,TEXT,GRAY,'center')
    for i,r in enumerate(systems):
        y=255+i*18
        label(L,y+3,r['name'],9.3,BOLD,INK)
        x=X(r['peak_hz'])
        gap='—'
        if r is not demo:
            end=X(r['nu_hz'])
            rule(x,y,end,y,GRAY,1)
            band_marker(end,y)
            power=int(np.floor(np.log10(r['ratio'])))
            gap=num(r['ratio']/10**power,2)+' × 10'+str(power).translate(sup)
        peak_marker(x,y)
        label(R,y+3,gap,9.5,BOLD,MINT if r is not demo else GRAY,'right')
    para(387,t('10 M☉ is a model only. The squares for Gaia BH3 and Sgr A* mark 15 and 220 GHz. Gaia BH3 has a 3.5σ upper limit. For M87* I use the compact component and its 95% interval.',
               '10 M☉ kuramsal bir örnek. Gaia BH3 ve Sgr A* için kareler 15 ve 220 GHz’i gösteriyor. Gaia BH3 için 3,5σ üst sınırını, M87* için kompakt bileşeni ve %95 aralığını kullandım.'),
         size=9.35,leading=13.5,color=GRAY,limit=402)

    def density(r):
        if r is gaia:
            return '< '+num(1e6*r['value'],1)+' '+t('µJy/beam','µJy/hüzme')
        if r is m87:
            return num(r['value'],2)+' −'+num(r['minus'],2)+'/+'+num(r['plus'],2)+' Jy'
        factor,digits,unit={'v404':(1e6,0,'µJy'),'cygnus':(1e3,1,'mJy'),'sgr':(1.,1,'Jy')}[r['source']]
        assert r['minus']==r['plus']
        return num(factor*r['value'],digits)+' ± '+num(factor*r['minus'],digits)+' '+unit

    rows=[]
    for r in observations:
        peak=num(r['peak_hz'],1)+' Hz'
        mass=num(r['mass_solar'],1)
        if r is sgr or r is m87:
            peak=num(r['peak_hz']*(1e3 if r is sgr else 1e6),3)+(' mHz' if r is sgr else ' µHz')
            mass=(num(r['mass_solar']/1e6,3)+'×10⁶' if r is sgr else num(r['mass_solar']/1e9,1)+'×10⁹')
        band=r['band'].removesuffix(' GHz')
        rows.append([r['name'],r['epoch'],mass,peak,band.replace('.',',') if tr else band,density(r)])
    table(414,[t('Source','Kaynak'),t('Epoch','Dönem'),'M / M☉',t('Peak','Tepe'),
               t('Band (GHz)','Bant (GHz)'),t('Flux density','Akı yoğunluğu')],
          rows,[9,143,212,296,367,D-9],21)
    heading(566,t('Cygnus X-1 and Sgr A* near 220 GHz','220 GHz civarında Cygnus X-1 ve Sgr A*'))
    ratio=sgr['value']/cyg['value']
    delta=ratio*np.hypot(sgr['plus']/sgr['value'],cyg['plus']/cyg['value'])
    comparison=num(ratio,0)+' ± '+num(delta,0)
    para(586,t(f'The mean flux density from Sgr A* was {comparison} times that from Cygnus X-1. The dates and bands differ. I propagated only the tabulated errors, assuming independence. JCMT also quotes about 20% photometric uncertainty. The ratio compares flux densities at Earth.',
               f'Sgr A*’ın ortalama akı yoğunluğu Cygnus X-1’in {comparison} katıydı. Tarihler ve bantlar farklı. Yalnızca tablodaki hataları bağımsız varsayarak hesaba kattım. JCMT için ayrıca yaklaşık %20 fotometrik belirsizlik bildirildi. Oran Dünya’daki akı yoğunluklarını karşılaştırıyor.'),size=9.8,leading=14,limit=616)
    note(631,85,t('No band contains the predicted peak',
                  'Hiçbir bant öngörülen tepeyi kapsamıyor'),
         t('These observations probe the surroundings of the black holes. None detects Hawking radiation. Even propagation is a challenge. In cold, unmagnetized plasma with 0.08 electrons per cm³, transverse waves below 2.54 kHz cannot propagate. The density varies along each line of sight.',
           'Gözlemler kara deliklerin çevresi hakkında bilgi veriyor. Hiçbirinde Hawking ışıması saptanmadı. Soğuk ve manyetik alansız bir plazmada cm³ başına 0,08 elektron varsa 2,54 kHz altındaki enine dalgalar yayılamaz. Yoğunluk görüş doğrultusu boyunca değişir.'))
    for offset,caption,r in [(0,'VLA · Hynes (2009)',v404),(101,'JCMT · Fender (2000)',cyg),
                             (214,'VLA · ATel 16832',gaia),(303,'ALMA/SMA · EHT (2022)',sgr),
                             (425,'M87* · EHT (2019)',m87)]:
        label(L+offset,740,caption,8,BOLD,MINT,url=r['url'])
    label(L,769,t('Explore the full set of bands ↗','Tüm bantları karşılaştır ↗'),9,BOLD,MINT,
          url='https://tihulu.github.io/400-Project-METU/observatory/'+t('','tr.html')+'#source-bands')
    label(L+189,769,t('Calculation and data ↗','Hesap ve veriler ↗'),9,BOLD,MINT,
          url='https://github.com/Tihulu/400-Project-METU/blob/main/further/source_bands.py')
    label(R,769,t('Plasma · Voyager 1 ↗','Plazma · Voyager 1 ↗'),9,BOLD,MINT,'right',url='https://doi.org/10.1126/science.1241681')
    pdf.showPage()
    pdf.save()


if __name__ == '__main__':
    report(False)
    report(True)
