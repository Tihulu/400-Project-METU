// SPDX-License-Identifier: AGPL-3.0-only
// Shared by the guide, the clean shell study and the multi-wavelength page.
;(()=>{
  'use strict';
  const data={"ogle":[[-6,1.2254,1.8031,1.6089],[-5.9,0.96033,1.4276,1.2601],[-5.8,0.76798,1.1329,1.0375],[-5.7,0.61346,0.90915,0.82993],[-5.6,0.48697,0.70782,0.66534],[-5.5,0.38893,0.56876,0.53188],[-5.4,0.30595,0.44893,0.41814],[-5.3,0.24431,0.35869,0.33226],[-5.2,0.19532,0.28816,0.26581],[-5.1,0.15629,0.23065,0.20995],[-5,0.12376,0.18506,0.16973],[-4.9,0.099723,0.14606,0.13643],[-4.8,0.079688,0.11756,0.10938],[-4.7,0.063987,0.094,0.087727],[-4.6,0.051432,0.075642,0.070534],[-4.5,0.041378,0.06138,0.056915],[-4.4,0.033335,0.049534,0.046277],[-4.3,0.027289,0.040396,0.037531],[-4.2,0.022293,0.033217,0.030572],[-4.1,0.018385,0.027552,0.025399],[-4,0.015276,0.022959,0.021216],[-3.9,0.012765,0.019387,0.017968],[-3.8,0.010845,0.01658,0.015292],[-3.7,0.0092667,0.01431,0.013142],[-3.6,0.0080222,0.012602,0.011551],[-3.5,0.0070436,0.011208,0.010296],[-3.4,0.00626,0.01003,0.0092568],[-3.3,0.005607,0.0091652,0.0083872],[-3.2,0.005073,0.0084583,0.0077792],[-3.1,0.0046679,0.007893,0.0072255],[-3,0.0043187,0.0074251,0.0067891],[-2.9,0.0040311,0.0071107,0.0064499],[-2.8,0.0037579,0.0068374,0.0062097],[-2.7,0.0035394,0.006642,0.0059519],[-2.6,0.0033558,0.0065007,0.0058032],[-2.5,0.0032246,0.0064004,0.0057036],[-2.4,0.0031056,0.0063686,0.0056238],[-2.3,0.0030054,0.0063549,0.0056272],[-2.2,0.0029219,0.006394,0.0056509],[-2.1,0.0028569,0.006489,0.0057048],[-2,0.0028101,0.0065942,0.0058043],[-1.9,0.002787,0.0067799,0.0059352],[-1.8,0.0027848,0.0070474,0.0060887],[-1.7,0.0027739,0.0073335,0.0062816],[-1.6,0.0027901,0.0077048,0.0065062],[-1.5,0.0028193,0.0081417,0.0067991],[-1.4,0.0028795,0.0086357,0.0071481],[-1.3,0.0029373,0.0092333,0.0074874],[-1.2,0.0030208,0.009905,0.0078861],[-1.1,0.0031118,0.010675,0.0083277],[-1,0.0032057,0.011446,0.0087436],[-0.9,0.003343,0.012286,0.009193],[-0.8,0.0035052,0.01315,0.0096343],[-0.7,0.0036269,0.013976,0.010023],[-0.6,0.0038347,0.014794,0.0104],[-0.5,0.0040455,0.015504,0.010681],[-0.4,0.0042704,0.016093,0.010961],[-0.3,0.0045351,0.016509,0.011146],[-0.2,0.0048236,0.016841,0.011263],[-0.1,0.0051875,0.016973,0.01131],[0,0.0055029,0.016773,0.011323],[0.1,0.0058729,0.016554,0.011391],[0.2,0.0063629,0.016253,0.011409],[0.3,0.0068002,0.015942,0.011469],[0.4,0.007359,0.015648,0.011744],[0.5,0.0078702,0.015398,0.011993],[0.6,0.0085353,0.015291,0.01229],[0.7,0.0092583,0.015452,0.012734],[0.8,0.0099816,0.015574,0.013307],[0.9,0.010868,0.015883,0.013895],[1,0.011723,0.016308,0.014416],[1.1,0.012757,0.016917,0.015333],[1.2,0.013876,0.01771,0.016155],[1.3,0.015096,0.018603,0.017176],[1.4,0.016706,0.019684,0.018618],[1.5,0.018244,0.021043,0.019982],[1.6,0.019946,0.022612,0.021513],[1.7,0.02217,0.024426,0.0235],[1.8,0.024589,0.026403,0.025728],[1.9,0.027129,0.02905,0.028427],[2,0.030249,0.031584,0.031139],[2.1,0.033722,0.035388,0.034657],[2.2,0.037937,0.039277,0.038952],[2.3,0.042724,0.044145,0.043173],[2.4,0.048287,0.049428,0.048658],[2.5,0.05487,0.055552,0.0555],[2.6,0.062982,0.063534,0.063131],[2.7,0.071013,0.072314,0.071943],[2.8,0.082493,0.083145,0.08264],[2.9,0.094737,0.09624,0.095487],[3,0.1101,0.1111,0.11152],[3.1,0.12938,0.13047,0.12939],[3.2,0.15105,0.15256,0.15283],[3.3,0.17742,0.18011,0.18046],[3.4,0.21313,0.21396,0.21238],[3.5,0.25441,0.25623,0.25551],[3.6,0.30681,0.30848,0.30682],[3.7,0.37077,0.37462,0.37354],[3.8,0.45684,0.45975,0.45668],[3.9,0.56736,0.57328,0.57014],[4,0.7096,0.71597,0.71386]],"gaia":[{"instrument":"UVES","bjd_utc":2459158.5333,"rv_kms":-383.2,"error_kms":0.3},{"instrument":"HERMES","bjd_utc":2460143.4948,"rv_kms":-364.05,"error_kms":0.2},{"instrument":"SOPHIE","bjd_utc":2460192.4359,"rv_kms":-363.15,"error_kms":0.02},{"instrument":"HERMES","bjd_utc":2460193.4833,"rv_kms":-363.24,"error_kms":0.2}],"peak":{"256":[[0.00390625,0.0078125,0.0032737667850911544],[0,0,0.006921961229476298],[0,0,0.0035878032434440536],[0.03515625,0.00390625,0.023467782265813145],[0,0,0.00776029460913438],[0,0.0078125,0.005346389676524492],[0.00390625,0.0078125,0.008880784065925927],[0,0,0.008661707770828642],[0.01171875,0,0.0035081278982713343],[0,0,0.006725149088941576],[0.00390625,0.01171875,0.008238003538963114],[0.0078125,0.0078125,0.004252810993012571],[0.0703125,0.00390625,0.027070901791111407],[0.0234375,0,0.011037769785428194],[0.00390625,0.00390625,0.005229614379848773],[0.0078125,0.00390625,0.012558697890370615],[0,0.00390625,0.010401988857383717],[0,0.00390625,0.0024051420463753756],[0,0,0.010985079115979644],[0.0078125,0.0078125,0.00633644965571231],[0,0.01171875,0.017321164928918255],[0.0078125,0,0.008344508574873146],[0.015625,0.00390625,0.00568761889087125],[0,0,0.005212940336990959]],"1024":[[0.01171875,0.0048828125,0.007048390894531298],[0.005859375,0.0048828125,0.003068983900786784],[0.0029296875,0.00390625,0.003843816382341192],[0.0048828125,0.00390625,0.003558800282236539],[0.0048828125,0.00390625,0.003480716426032113],[0.001953125,0.0029296875,0.0045679991148125905],[0.0009765625,0.001953125,0.002856129115128744],[0.005859375,0.001953125,0.004408911533009581],[0.0009765625,0.0009765625,0.005070584021260151],[0.0009765625,0.001953125,0.001541717784050916],[0.0068359375,0.001953125,0.005115309517052902],[0.0048828125,0,0.0033415702269803138],[0.001953125,0.0009765625,0.003641711522486516],[0.001953125,0.0029296875,0.004196703994412187],[0.001953125,0.00390625,0.0025826629367302636],[0.0009765625,0.0029296875,0.0021219687045572113],[0.0048828125,0.00390625,0.004263018726003019],[0.001953125,0,0.004821746453843721],[0.0009765625,0.001953125,0.002950193525165879],[0.0009765625,0.00390625,0.004002482894341138],[0.0029296875,0.00390625,0.005931102841127838],[0.00390625,0.001953125,0.005077894753692502],[0.005859375,0,0.004864378947602126],[0.0048828125,0.0029296875,0.003880978126472665]],"4096":[[0.004150390625,0.0029296875,0.002701503590813711],[0.00341796875,0.0048828125,0.0042082316772083656],[0.004638671875,0.00390625,0.0045441568626507205],[0.00244140625,0.00341796875,0.0035163355664702086],[0.0029296875,0.003173828125,0.0036131992160944064],[0.003662109375,0.003173828125,0.0027357734012246324],[0.00341796875,0.00390625,0.004332857355106409],[0.00439453125,0.0029296875,0.002995633196513741],[0.005126953125,0.003662109375,0.0036429986566870794],[0.0029296875,0.0048828125,0.0040138649552858025],[0.003173828125,0.002685546875,0.0027383334739478973],[0.00341796875,0.004638671875,0.0030695257346916374],[0.00244140625,0.00537109375,0.0031487795387510624],[0.002685546875,0.003662109375,0.003164160720834757],[0.00390625,0.002685546875,0.0032417336866723827],[0.005859375,0.0029296875,0.0026792305337568372],[0.002685546875,0.002685546875,0.004721150135589191],[0.005615234375,0.00341796875,0.006820664233839074],[0.00439453125,0.00439453125,0.003428213816574898],[0.00146484375,0.002197265625,0.0020355731227419877],[0.00341796875,0.005615234375,0.0024176420651748493],[0.00146484375,0.00244140625,0.002946221719891315],[0.00439453125,0.0029296875,0.00433326065616748],[0.00244140625,0.005615234375,0.004073334824528804]],"16384":[[0.00372314453125,0.0032958984375,0.0034066517667382815],[0.00347900390625,0.0032958984375,0.003107188920954663],[0.00347900390625,0.00384521484375,0.0034526670423045244],[0.00250244140625,0.0029296875,0.0032676757053556093],[0.00457763671875,0.00341796875,0.0039346293674299955],[0.0037841796875,0.0032958984375,0.0030649557729354577],[0.0035400390625,0.00299072265625,0.0037683030091945303],[0.00323486328125,0.00299072265625,0.003389566270076621],[0.00445556640625,0.00335693359375,0.003632808018884549],[0.00341796875,0.00274658203125,0.003532798794585195],[0.00421142578125,0.00311279296875,0.004099523140055034],[0.0035400390625,0.0032958984375,0.0035970644730065403],[0.00311279296875,0.0028076171875,0.00352209274710857],[0.00323486328125,0.0029296875,0.003624655628201763],[0.00311279296875,0.00311279296875,0.003020992717082265],[0.00390625,0.00286865234375,0.0036666368039716384],[0.0030517578125,0.0032958984375,0.0028820481227172503],[0.00311279296875,0.0030517578125,0.0036363196994223996],[0.00299072265625,0.0032958984375,0.0037311057882179663],[0.00323486328125,0.00360107421875,0.0030967527118444496],[0.0035400390625,0.00335693359375,0.0027672778694715007],[0.0037841796875,0.002685546875,0.003529115009983569],[0.00396728515625,0.0035400390625,0.0030486773223041166],[0.001708984375,0.0035400390625,0.0026692977670052633]]},"w":0.228,"ideal":0.0032567891154408773,"bose":0.0032567891154408786,"bands":[{"id":"v404_140","source":"v404","instrument":"WSRT","epoch":"2003-07","band":"1.40 GHz","kind":"density","value":0.00018,"minus":0.00008,"plus":0.00008,"limit":"","ref":"H4","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"Jy","peak_hz":818.5834199787743,"low_hz":null,"nu_hz":1400000000,"high_hz":null,"ratio":1710271.6300267868,"x_low":9800309.662288195,"log10_occupation_low":-4256220.407274884},{"id":"v404_480","source":"v404","instrument":"WSRT","epoch":"2003-07","band":"4.80 GHz","kind":"density","value":0.00019,"minus":0.00003,"plus":0.00003,"limit":"","ref":"H4","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"Jy","peak_hz":818.5834199787743,"low_hz":null,"nu_hz":4800000000,"high_hz":null,"ratio":5863788.445806126,"x_low":33601061.69927381,"log10_occupation_low":-14592755.682085317},{"id":"v404_486","source":"v404","instrument":"VLA","epoch":"2003-07","band":"4.86 GHz","kind":"density","value":0.000201,"minus":0.00001,"plus":0.00001,"limit":"","ref":"H4","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"Jy","peak_hz":818.5834199787743,"low_hz":null,"nu_hz":4860000000,"high_hz":null,"ratio":5937085.801378703,"x_low":34021074.97051474,"log10_occupation_low":-14775165.128111385},{"id":"v404_860","source":"v404","instrument":"VLA","epoch":"2003-07","band":"8.60 GHz","kind":"density","value":0.000193,"minus":0.00001,"plus":0.00001,"limit":"","ref":"H4","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"Jy","peak_hz":818.5834199787743,"low_hz":null,"nu_hz":8600000000,"high_hz":null,"ratio":10505954.298735976,"x_low":60201902.21119891,"log10_occupation_low":-26145353.93040286},{"id":"v404_r","source":"v404","instrument":"IAC80","epoch":"2003-07","band":"R · 455 THz","kind":"density","value":0.000562,"minus":0.000005,"plus":0.000005,"limit":"","ref":"H4","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"Jy","peak_hz":818.5834199787743,"low_hz":null,"nu_hz":455000000000000,"high_hz":null,"ratio":555838279758.7057,"x_low":3185100640243.6636,"log10_occupation_low":-1383271632364.3374},{"id":"v404_uv","source":"v404","instrument":"HST","epoch":"2003-07","band":"F330W · 893 THz","kind":"density","value":8.9e-7,"minus":1.1e-7,"plus":1.1e-7,"limit":"","ref":"H4","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"Jy","peak_hz":818.5834199787743,"low_hz":null,"nu_hz":893000000000000,"high_hz":null,"ratio":1090908975438.5146,"x_low":6251197520302.397,"log10_occupation_low":-2714860588354.622},{"id":"v404_x","source":"v404","instrument":"Chandra","epoch":"2003-07","band":"0.3–7 keV","kind":"band","value":2.91e-16,"minus":null,"plus":null,"limit":"","ref":"H3","name":"V404 Cyg","mass_solar":9,"mass_url":"https://arxiv.org/abs/1004.5358","url":"https://doi.org/10.1111/j.1365-2966.2009.15419.x","value_unit":"W m⁻²","peak_hz":818.5834199787743,"low_hz":72539677262547540,"nu_hz":350399930752856060,"high_hz":1692592469459442700,"ratio":428056471949971.7,"x_low":507793785696722.8,"log10_occupation_low":-220532039072849.1},{"id":"cyg_146","source":"cygnus","instrument":"JCMT/SCUBA","epoch":"1998-05/06","band":"146 GHz","kind":"density","value":0.0089,"minus":0.0021,"plus":0.0021,"limit":"","ref":"F2","name":"Cygnus X-1","mass_solar":21.2,"mass_url":"https://arxiv.org/abs/2102.09091","url":"https://arxiv.org/pdf/astro-ph/9910184#page=2","value_unit":"Jy","peak_hz":347.5118292362721,"low_hz":null,"nu_hz":146000000000,"high_hz":null,"ratio":420129583.2745167,"x_low":2407453846.5646367,"log10_occupation_low":-1045543920.9997795},{"id":"cyg_221","source":"cygnus","instrument":"JCMT/SCUBA","epoch":"1998-05/06","band":"221 GHz","kind":"density","value":0.0133,"minus":0.0016,"plus":0.0016,"limit":"","ref":"F2","name":"Cygnus X-1","mass_solar":21.2,"mass_url":"https://arxiv.org/abs/2102.09091","url":"https://arxiv.org/pdf/astro-ph/9910184#page=2","value_unit":"Jy","peak_hz":347.5118292362721,"low_hz":null,"nu_hz":221000000000,"high_hz":null,"ratio":635949574.6826588,"x_low":3644159589.662909,"log10_occupation_low":-1582638400.9654198},{"id":"cyg_soft","source":"cygnus","instrument":"RXTE","epoch":"2005-05-23","band":"3–20 keV","kind":"band","value":1.19e-11,"minus":null,"plus":null,"limit":"","ref":"R2","name":"Cygnus X-1","mass_solar":21.2,"mass_url":"https://arxiv.org/abs/2102.09091","url":"https://doi.org/10.1088/0004-637X/736/1/63","value_unit":"W m⁻²","peak_hz":347.5118292362721,"low_hz":725396772625475500,"nu_hz":1872966413180716500,"high_hz":4835978484169837000,"ratio":5389647936005347,"x_low":11961364729745026,"log10_occupation_low":-5194754698160445},{"id":"cyg_hard","source":"cygnus","instrument":"RXTE","epoch":"2005-05-23","band":"20–200 keV","kind":"band","value":2.41e-11,"minus":null,"plus":null,"limit":"","ref":"R2","name":"Cygnus X-1","mass_solar":21.2,"mass_url":"https://arxiv.org/abs/2102.09091","url":"https://doi.org/10.1088/0004-637X/736/1/63","value_unit":"W m⁻²","peak_hz":347.5118292362721,"low_hz":4835978484169837000,"nu_hz":15292706725545216000,"high_hz":48359784841698360000,"ratio":44006291121525416,"x_low":79742431531633520,"log10_occupation_low":-34631697987736308},{"id":"gaia_15","source":"gaia","instrument":"VLA","epoch":"2024-08/09","band":"12–18 GHz","kind":"upper","value":0.0000023,"minus":null,"plus":null,"limit":"3.5σ","ref":"A","name":"Gaia BH3","mass_solar":32.7,"mass_url":"https://arxiv.org/abs/2404.10486","url":"https://www.astronomerstelegram.org/?read=16832","value_unit":"Jy/beam","peak_hz":225.29818898498368,"low_hz":12000000000,"nu_hz":15000000000,"high_hz":18000000000,"ratio":66578431.31175707,"x_low":305209643.7684039,"log10_occupation_low":-132550864.112275},{"id":"gaia_x","source":"gaia","instrument":"Chandra","epoch":"2024-05-25","band":"2–10 keV","kind":"band","value":3.25e-18,"minus":null,"plus":null,"limit":"90%","ref":"C1","name":"Gaia BH3","mass_solar":32.7,"mass_url":"https://arxiv.org/abs/2404.10486","url":"https://arxiv.org/abs/2406.07602","value_unit":"W m⁻²","peak_hz":225.29818898498368,"low_hz":483597848416983600,"nu_hz":1081357662833014500,"high_hz":2417989242084918300,"ratio":4799673125224668,"x_low":12299893920209512,"log10_occupation_low":-5341776057542347},{"id":"sgr_22","source":"sgr","instrument":"EAVN","epoch":"2017-04","band":"22 GHz","kind":"density","value":1.07,"minus":0.11,"plus":0.11,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":22000000000,"high_hz":null,"ratio":12831652243885.1,"x_low":73528767747202.56,"log10_occupation_low":-31933138093755.867},{"id":"sgr_43","source":"sgr","instrument":"EAVN","epoch":"2017-04","band":"43 GHz","kind":"density","value":1.35,"minus":0.14,"plus":0.14,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":43000000000,"high_hz":null,"ratio":25080047567593.605,"x_low":143715318778623.2,"log10_occupation_low":-62414769910522.83},{"id":"sgr_86","source":"sgr","instrument":"GMVA","epoch":"2017-04","band":"86 GHz","kind":"density","value":1.9,"minus":0.2,"plus":0.2,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":86000000000,"high_hz":null,"ratio":50160095135187.21,"x_low":287430637557246.4,"log10_occupation_low":-124829539821045.66},{"id":"sgr_88","source":"sgr","instrument":"GMVA","epoch":"2017-04","band":"88 GHz","kind":"density","value":1.9,"minus":0.2,"plus":0.2,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":88000000000,"high_hz":null,"ratio":51326608975540.4,"x_low":294115070988810.25,"log10_occupation_low":-127732552375023.47},{"id":"sgr_98","source":"sgr","instrument":"GMVA","epoch":"2017-04","band":"98 GHz","kind":"density","value":2,"minus":0.2,"plus":0.2,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":98000000000,"high_hz":null,"ratio":57159178177306.35,"x_low":327537238146629.56,"log10_occupation_low":-142247615144912.47},{"id":"sgr_100","source":"sgr","instrument":"GMVA","epoch":"2017-04","band":"100 GHz","kind":"density","value":2.1,"minus":0.2,"plus":0.2,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":100000000000,"high_hz":null,"ratio":58325692017659.55,"x_low":334221671578193.44,"log10_occupation_low":-145150627698890.28},{"id":"sgr_220","source":"sgr","instrument":"ALMA/SMA","epoch":"2017-04","band":"213–229 GHz","kind":"density","value":2.4,"minus":0.2,"plus":0.2,"limit":"","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":213000000000,"nu_hz":220000000000,"high_hz":229000000000,"ratio":128316522438851,"x_low":711892160461552,"log10_occupation_low":-309170836998636.3},{"id":"sgr_k","source":"sgr","instrument":"VLT/NACO","epoch":"2017-04-07","band":"K · 138 THz","kind":"upper","value":0.003,"minus":null,"plus":null,"limit":"UL","ref":"E2","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"Jy","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":138000000000000,"high_hz":null,"ratio":80489454984370180,"x_low":461225906777906940,"log10_occupation_low":-200307866224468600},{"id":"sgr_q1","source":"sgr","instrument":"Chandra/NuSTAR","epoch":"2017-04","band":"0.568 EHz","kind":"sed","value":7e-16,"minus":2e-16,"plus":1.5e-16,"limit":"","ref":"EQ","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":568000000000000000,"high_hz":null,"ratio":331289930660306200000,"x_low":1.8983790945641386e+21,"log10_occupation_low":-824455565329696800000},{"id":"sgr_q2","source":"sgr","instrument":"Chandra/NuSTAR","epoch":"2017-04","band":"0.784 EHz","kind":"sed","value":4.9e-16,"minus":1.1e-16,"plus":6e-17,"limit":"","ref":"EQ","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":784000000000000000,"high_hz":null,"ratio":457273425418450800000,"x_low":2.6202979051730365e+21,"log10_occupation_low":-1.1379809211592999e+21},{"id":"sgr_q3","source":"sgr","instrument":"Chandra/NuSTAR","epoch":"2017-04","band":"1.08 EHz","kind":"sed","value":3.3e-16,"minus":5e-17,"plus":1e-17,"limit":"","ref":"EQ","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":1080000000000000000,"high_hz":null,"ratio":629917473790723100000,"x_low":3.609594053044489e+21,"log10_occupation_low":-1.567626779148015e+21},{"id":"sgr_q4","source":"sgr","instrument":"Chandra/NuSTAR","epoch":"2017-04","band":"1.49 EHz","kind":"sed","value":2.5e-16,"minus":4e-17,"plus":2.5e-16,"limit":"","ref":"EQ","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":1490000000000000000,"high_hz":null,"ratio":869052811063127200000,"x_low":4.979902906515082e+21,"log10_occupation_low":-2.1627443527134651e+21},{"id":"sgr_q5","source":"sgr","instrument":"Chandra/NuSTAR","epoch":"2017-04","band":"2.06 EHz","kind":"sed","value":8e-17,"minus":2e-17,"plus":9e-17,"limit":"","ref":"EQ","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":2060000000000000000,"high_hz":null,"ratio":1.2015092555637866e+21,"x_low":6.884966434510785e+21,"log10_occupation_low":-2.9901029305971397e+21},{"id":"sgr_f1","source":"sgr","instrument":"Chandra","epoch":"2017-04-11","band":"1.57 EHz","kind":"sed","value":5.63e-15,"minus":3.36e-15,"plus":5.06e-15,"limit":"","ref":"EF","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":1570000000000000000,"high_hz":null,"ratio":915713364677254800000,"x_low":5.247280243777637e+21,"log10_occupation_low":-2.2788648548725778e+21},{"id":"sgr_f2","source":"sgr","instrument":"NuSTAR","epoch":"2017-04-11","band":"9.55 EHz","kind":"sed","value":7.8e-16,"minus":7.3e-16,"plus":8.6e-16,"limit":"","ref":"EF","name":"Sgr A*","mass_solar":4297000,"mass_url":"https://arxiv.org/abs/2112.07478","url":"https://doi.org/10.3847/2041-8213/ac6675","value_unit":"W m⁻²","peak_hz":0.0017145103048194015,"low_hz":null,"nu_hz":9550000000000000000,"high_hz":null,"ratio":5.570103587686487e+21,"x_low":3.1918169635717474e+22,"log10_occupation_low":-1.3861884945244023e+22},{"id":"m87_230","source":"m87","instrument":"EHT + VLBI","epoch":"2017-04","band":"230 GHz","kind":"density","value":0.66,"minus":0.1,"plus":0.16,"limit":"","ref":"M","name":"M87*","mass_solar":6500000000,"mass_url":"https://arxiv.org/abs/1906.11243","url":"https://doi.org/10.3847/2041-8213/ab0e85","value_unit":"Jy","peak_hz":0.0000011334231968936874,"low_hz":null,"nu_hz":230000000000,"high_hz":null,"ratio":202925086261114780,"x_low":1162814519454036000,"log10_occupation_low":-505003929275869250}]}, root=document.getElementById('stellar');
  if(!root)return;
  const {PI:pi,sqrt,cos,sin,log10,abs,max,min}=Math;
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const $=k=>document.getElementById('st-'+k);
  const gold='#ffc182', blue='#86e7df', ink='#eff3f8',gray='#a8bacd',line='#3b5261';
  const n=(v,d=4)=>Number(v.toPrecision(d)).toLocaleString(tr?'tr-TR':'en-US',{useGrouping:false,
    maximumSignificantDigits:d,notation:v!==0&&(abs(v)<.001||abs(v)>=1e5)?'scientific':'standard'}).replace('E','e');
  const pct=v=>tr?'%'+n(100*v):n(100*v)+'%';
  const val=(k,v,unit='',d=4)=>{$(k).dataset.value=String(v);$(k).textContent=n(v,d)+unit;};
  const text=(k,s)=>$(k).textContent=s;
  const gm=1.3271244e20,c=299792458,h=6.62607015e-34,G=6.67430e-11,solar=gm/G;
  const hzUnit=sqrt(1e6*1.602176634e-19**2/(9.1093837139e-31*8.8541878188e-12))/(2*pi);
  const voyager=Math.log10(.08), q=Math.exp(-8*pi*data.w);
  const source=(href,label)=>{$('ref').href=href;text('ref',label+' ↗');};
  const label=(x,y,s,color=gray,anchor='middle')=>`<text x="${x}" y="${y}" style="fill:${color}" text-anchor="${anchor}">${s}</text>`;
  const mark=(x,y,r,color)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${color}" stroke="#09131d" stroke-width=".8"/>`;
  const path=(x,y,a,b,color=line,w=1)=>`<path d="M${x} ${y}L${a} ${b}" stroke="${color}" stroke-width="${w}"/>`;
  const width=k=>max(190,Math.round($(k).getBoundingClientRect().width));
  function display(k,w,height,g){
    $(k).setAttribute('viewBox',`0 0 ${w} ${height}`);
    $(k).innerHTML=g;
  }
  function limits(m){
    const x=log10(m), rows=data.ogle;
    if(x < -6-1e-10||x > 4+1e-10)return null;
    const i=max(0,min(99,Math.floor((x+6)*10))), a=rows[i],b=rows[i+1];
    const f=max(0,min(1,(x-a[0])/(b[0]-a[0])));
    return [1,2,3].map(j=>a[j]*(b[j]/a[j])**f);
  }
  // Rounded Gaia BH3 solution from Table 2, checked against Table C.1.
  function velocity(bjd){
    const p=4253.1,e=.7291,omega=77.34*pi/180;
    const K=2*pi*16.17*149597870.7*sin(110.58*pi/180)/(p*86400*sqrt(1-e*e));
    const a=2*pi*(bjd-2458177.39)/p;
    let E=a;
    for(let i=0;i<12;i++)E-=(E-e*sin(E)-a)/(1-e*cos(E));
    const nu=Math.atan2(sqrt(1-e*e)*sin(E),cos(E)-e);
    return -357.31+K*(cos(nu+omega)+e*cos(omega));
  }
  let m,freq,critical,temperature;
  const at=x=>abs(m/x-1)<1e-7;
  function plasma(){
    const ne=10**+$('ne').value,fp=hzUnit*sqrt(ne);
    val('density',ne);val('fp',fp,' Hz');val('freq',freq,' Hz',5);
    $('dilute').disabled=critical<=1e-22;
    const w=width('wave'),lo=Math.floor(log10(min(fp,freq)))-1,hi=Math.ceil(log10(max(fp,freq)))+1;
    const x=f=>14+(w-28)*(log10(f)-lo)/(hi-lo),p=x(fp),s=x(freq);
    let g=path(14,32,w-14,32,line,3)+path(p,32,w-14,32,blue,3);
    const step=max(1,Math.ceil(54*(hi-lo)/(w-28)));
    for(let i=lo;i<=hi;i+=step){
      const a=x(10**i);
      g+=path(a,37,a,42)+label(a,56,'1e'+i,gray,a<27?'start':a>w-27?'end':'middle');
    }
    g+=path(p,13,p,35,blue,1.4)+mark(s,32,5,gold)+label(p,10,'νₚ',blue)+label(s,23,'ν*',gold);
    display('wave',w,63,g);
    text('pass',(freq>fp?t('The peak clears this local cutoff.','Tepe bu yerel eşiğin üzerinde.'):
      t('The peak cannot propagate through this plasma.','Tepe frekansındaki dalga bu plazmada yayılamaz.'))+
      t(' At this mass the critical density is ',' Bu kütlede kritik yoğunluk ')+n(critical)+' cm⁻³.');
    text('cmb',t('At ','')+n(temperature)+' K'+t(', the hole is colder than the microwave background by a factor of ',
      ' sıcaklığındaki kara delik için mikrodalga arka planının sıcaklığı bunun ')+n(2.72548/temperature)+
      t('. In that bath, photon absorption outweighs emission. The spectrum shows only outgoing photons.',
        ' katı. Bu ortamda kara delik yaydığından daha fazla foton enerjisi soğurur. Tayf yalnızca yayımı gösteriyor.'));
  }
  function evidence(){
    const bounds=limits(m),w=width('obschart'),X=(v,l,r)=>14+(w-28)*(v-l)/(r-l);
    const bar=(x,y,a,b)=>path(a,y,b,y,blue,2)+path(a,y-5,a,y+5,blue)+path(b,y-5,b,y+5,blue)+mark(x,y,4.7,blue);
    let g='',height=122;
    const named=data.bands.find(r=>at(r.mass_solar));
    text('title',(named?named.name+' · ':'')+n(m,6)+' M☉');
    text('tag',t('Schwarzschild reference','Schwarzschild modeli'));
    text('context',at(10)?t('10 M☉ is a reference mass. V404 Cyg is a nearby example in mass at 9 M☉. Its measured flux belongs to that binary alone.',
      '10 M☉ bir referans kütle. Ona kütlece yakın olan V404 Cyg için 9 M☉ alıyorum. Ölçülen akı yalnızca bu ikili sisteme ait.'):
      at(9)?t('I adopt the estimated 9 solar masses of V404 Cyg. Its companion contributes to the visible light.',
      'V404 Cyg için 9 Güneş kütlesi kestirimini kullandım. Görünür ışığa eşlikçi yıldız da katkıda bulunuyor.'):
      at(6.5e9)?t('I use the EHT mass of 6.5 billion solar masses and compare it with the compact radio emission from the nucleus.',
      'EHT’nin 6,5 milyar Güneş kütlesi kestirimini ve çekirdeğin kompakt radyo ışınımını karşılaştırıyorum.'):
      at(21.2)?t('Radio astrometry and optical data give 21.2 ± 2.2 M☉. I use that mass and omit spin and accretion.',
      'Radyo astrometrisi ve optik veriler 21,2 ± 2,2 M☉ veriyor. Bu kütleyi kullanıp dönme ve madde yığılmasını ihmal ettim.'):
      at(32.7)?t('Gaia inferred 32.70 ± 0.82 M☉ from the orbit of a visible star. The peak frequency comes from that mass.',
      'Gaia, görünür yıldızın yörüngesinden 32,70 ± 0,82 M☉ kütle çıkardı. Tepe frekansını bu kütleden hesapladım.'):
      at(4297000)?t('I use the stellar-orbit mass of (4.297 ± 0.013) million solar masses for the Galactic centre.',
      'Galaksi merkezi için yıldız yörüngelerinden çıkarılan 4,297 ± 0,013 milyon Güneş kütlesini kullandım.'):
      t('This is a trial mass. Change the plasma density below or choose a measured system to test its orbit or shadow.',
      'Bu bir deneme kütlesi. Aşağıda plazma yoğunluğunu değiştir veya yörüngeyi ya da gölgeyi sınamak için gözlenmiş bir sistem seç.'));
    const note=$('ogle');
    note.hidden=!bounds;
    note.dataset.value=bounds?bounds[0]:'';
    if(bounds)note.innerHTML=`<a href="https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt">OGLE · ${t('strict 95% limit','%95 sıkı üst sınır')} ↗</a> <b>${bounds[0]<1?pct(bounds[0]):'—'}</b>`;
    $('rv').hidden=!at(32.7);
    $('shadow').hidden=!at(4297000);
    if(at(32.7))$('rvrows').innerHTML=data.gaia.map(r=>
      '<tr><td>'+n(r.bjd_utc,11)+'</td><td>'+n(r.rv_kms,6)+' ± '+n(r.error_kms)+'</td><td>'+n(velocity(r.bjd_utc),5)+'</td></tr>').join('');
    if(at(32.7)){
      text('test',t('Does the orbit predict the spectra?','Yörünge tayfları öngörüyor mu?'));
      text('obs',t('I used the published orbit to predict the companion’s radial velocity at four epochs left out of the Gaia fit. The plot shows observed minus predicted velocity.',
        'Yayımlanan yörüngeyle, Gaia uyumuna katılmayan dört tarihte eşlikçi yıldızın radyal hızını hesapladım. Grafik ölçülen hızdan tahmini çıkarıyor.'));
      height=175;
      const x=v=>w*.57+v*w*.40;
      g=path(x(0),4,x(0),141,ink);
      data.gaia.forEach(({instrument,bjd_utc,rv_kms,error_kms},i)=>{
        const v=rv_kms-velocity(bjd_utc),y=18+i*34;
        g+=label(0,y+4,instrument,gray,'start')+bar(x(v),y,x(v-error_kms),x(v+error_kms));
      });
      for(const tick of [-.5,0,.5])g+=label(x(tick),159,n(tick));
      g+=label(w,173,'km/s',gray,'end');
      text('interpret',t('RMS residual 0.44 km/s. Bars show spectral errors only. The systemic velocity alone has an uncertainty of 0.44 km/s. These four spectra check the orbit, not Hawking photons.',
        'Hız farklarının karelerinin ortalamasının karekökü (RMS) 0,44 km/s. Çubuklar yalnızca tayf ölçümünün hatasını gösteriyor. Sistemik hızın tek başına belirsizliği 0,44 km/s. Dört tayf yörüngeyi sınıyor.'));
      source('https://www.eso.org/public/archives/releases/sciencepapers/eso2408/eso2408a-panuzzo-et-al.pdf#page=14','Gaia · '+t('Tables 2 and C.1','Tablo 2 ve C.1'));
    }else if(at(4297000)){
      text('test',t('How wide is the shadow?','Gölgenin çapı ne kadar?'));
      text('obs',t('The orbit fit gives θg = GM/(Dc²) = 5.125 μas. For a nonrotating hole, 6√3 θg predicts a diameter of 53.26 μas. EHT infers 48.7 ± 7.0 μas.',
        'Yörünge uyumundan θg = GM/(Dc²) = 5,125 μas. Dönmeyen bir kara deliğin gölge çapı 6√3 θg = 53,26 μas. EHT’nin çıkardığı çap 48,7 ± 7,0 μas.'));
      const x=v=>X(v,35,65),pred=6*sqrt(3)*5.125;
      g=label(0,14,'EHT · 48.7 ± 7.0 μas',blue,'start')+bar(x(48.7),39,x(41.7),x(55.7))+
        path(x(pred),18,x(pred),62,gold,2)+label(x(pred),78,n(pred),gold)+path(14,90,w-14,90);
      for(const v of [35,45,55,65])g+=label(x(v),108,v);
      text('interpret',t('The prediction falls inside the quoted interval. The bright ring measures 51.8 ± 2.3 μas. Inferring the shadow from it takes a model. This checks light bending, not the cavity energy.',
        'Öngörü yayımlanan aralıkta kalıyor. Parlak halkanın çapı 51,8 ± 2,3 μas. Bundan gölge çapını çıkarmak için bir model gerekiyor. Burada ışığın bükülmesini sınıyoruz.'));
      source('https://doi.org/10.3847/2041-8213/ac6674','EHT · '+t('Table 1','Tablo 1'));
    }else if(at(21.2)){
      text('test',t('How far can the peak move?','Tepe ne kadar kayabilir?'));
      const low=freq*m/23.4,high=freq*m/19;
      text('obs',t('Using the two ends of the mass interval, the predicted vacuum peak spans ','Kütle aralığının iki ucunda, vakumdaki tepe frekansı ')+
        n(low)+'–'+n(high)+t(' Hz. More mass gives a lower frequency.',' Hz aralığına düşüyor. Kütle büyüdükçe frekans azalıyor.'));
      const x=v=>X(v,300,400);
      g=label(0,16,t('Frequency from mass · Hz','Kütleden hesaplanan frekans · Hz'),blue,'start')+
        bar(x(freq),45,x(low),x(high))+path(14,70,w-14,70);
      for(const v of [300,350,400])g+=label(x(v),90,v);
      text('interpret',t('The interval propagates the published mass uncertainty alone. The X-rays in this binary are associated with accretion. No thermal peak was measured here.',
        'Aralık yalnız yayımlanan kütle belirsizliğinden geliyor. İkilideki X ışınları madde yığılmasıyla ilişkili. Burada bir Hawking tepesi ölçülmedi.'));
      source('https://arxiv.org/abs/2102.09091','Miller-Jones et al. (2021)');
    }else if(bounds){
      text('test',t('How much dark matter could they make up?','Karanlık maddenin ne kadarını oluşturabilirler?'));
      text('obs',t('OGLE measured the brightening of stars in the Large Magellanic Cloud. Each row gives a 95% upper limit for compact objects of this mass.',
        'OGLE, Büyük Macellan Bulutu’ndaki yıldızların parlaklık değişimlerini izledi. Her satır bu kütledeki kompakt cisimlerin payına %95 düzeyinde üst sınır veriyor.'));
      height=156;
      bounds.forEach((v,i)=>{
        const y=15+49*i;
        g+=label(0,y,[t('Strict','Sıkı'), 'Cautun','Han & Gould'][i],ink,'start')+label(w,y,pct(v),blue,'end')+
         path(0,y+14,w,y+14,line,6)+path(0,y+14,w*v/max(...bounds),y+14,blue,6);
      });
      text('interpret',t('The three analyses make different assumptions about the origin of the lensing events. These limits apply to an entire population with one mass. They do not measure light from an individual black hole.',
        'Üç analiz merceklenme olaylarının kökeni için farklı varsayımlar kullanıyor. Sınırlar tek kütleli bir topluluğun tamamına ait. Burada tek bir kara delikten gelen ışık ölçülmüyor.'));
      source('https://arxiv.org/abs/2403.02386','Mróz et al. (2024)');
    }else{
      text('test',t('Beyond the OGLE table','OGLE tablosunun ötesinde'));
      text('obs',t('This mass lies outside the published range of 10⁻⁶–10⁴ M☉. I do not extend the curve. An angular test also needs a distance.',
        'Kütle, tablonun 10⁻⁶–10⁴ M☉ aralığının dışında. Eğriyi uzatmıyorum. Açısal bir sınama için uzaklığı da bilmek gerekir.'));
      text('interpret',t('Select Sgr A* for a shadow diameter derived from an image and a prediction from stellar orbits.',
        'Görüntüden çıkarılan gölge çapı ile yıldız yörüngelerinden gelen öngörüyü karşılaştırmak için Sgr A* seç.'));
      source('https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt','OGLE');
    }
    $('obschart').style.display=g?'block':'none';
    display('obschart',w,height,g);
  }
  function quantum(){
    const S=+$('budget').value, runs=data.peak[S],w=width('trials');
    const mean=i=>runs.reduce((sum,r)=>sum+r[i],0)/runs.length;
    const top=1.1*max(...runs.flatMap(r=>r.slice(0,2)),data.bose);
    const y=v=>116-100*v/top,x=j=>47+j*(w-62)/23;
    let g=path(42,116,w-5,116)+label(38,120,0,gray,'end')+label(38,16,n(top,2),gray,'end');
    for(let i=0;i<24;i++){
      const [v,d]=runs[i];
      g+=path(x(i),y(v),x(i),y(d),'#426371')+mark(x(i)-1.5,y(v),3.7,gold)+mark(x(i)+1.5,y(d),3.7,blue);
      if([0,5,11,17,23].includes(i))g+=label(x(i),137,i+1);
    }
    g+=path(42,y(data.bose),w-5,y(data.bose),ink,1.15);
    display('trials',w,144,g);
    val('bose',data.bose,'',6);val('vqe',mean(0),'',6);val('direct',mean(1),'',6);
    text('diagnosis',t('Ideal eight-level VQE','Sekiz düzeyli ideal VQE')+' ≈ '+n(data.ideal,6)+'. '+
      t('Before the final readout the trained states give ','Son okumadan önce eğitilmiş durumların ortalaması ')+n(mean(2),6)+
      t('. The measured VQE mean is ','. Ölçülen VQE ortalaması Bose değerinin ')+n(mean(0)/data.bose)+
      t(' × Bose. Only vacuum appeared in ',' katı. Yalnızca vakum ölçülen VQE denemeleri ')+runs.filter(r=>!r[0]).length+'/24.');
  }
  // Factorized Ry–CX pairs. Sample the XX and YY parities and Z marginals
  // used by field_shots.pair_costs. Independent shots per basis and readout.
  function browserFit(S,seed){
    let state=seed>>>0;
    function random(){
      state=(state+0x6D2B79F5)>>>0;
      let a=Math.imul(state^(state>>>15),1|state);
      a^=a+Math.imul(a^(a>>>7),61|a);
      return ((a^(a>>>14))>>>0)/4294967296;
    }
    function sample(mu){
      const threshold=(1+mu)/2;
      let count=0;
      for(let j=0;j<S;j++)if(random()<threshold)count++;
      return 2*count/S-1;
    }
    const weights=[1,2,4],initial=weights.map(()=>pi*(random()-.5));
    const fit=weights.map((k,j)=>{
      const t=q**(k/2), z=(1-t*t)/(1+t*t),x=2*t/(1+t*t);
      const cost=a=>.75-(1+2*z*sample(cos(a))+x*(sample(sin(a))-sample(-sin(a))))/4;
      const a=initial[j],c0=cost(a),p=cost(a+pi/2),m=cost(a-pi/2);
      const A=c0-(p+m)/2,B=(p-m)/2;
      return a+(A||B?Math.atan2(-B,-A):0);
    });
    const read=theta=>weights.reduce((sum,k,j)=>sum+k*(1-sample(cos(theta[j])))/2,0);
    return [read(fit),read(weights.map(k=>2*Math.atan(q**(k/2))))];
  }
  function shell(row,backend){
    const rg=gm*m/c**2, scale=25*(h/(2*pi))**2/(9.1093837139e-31*rg**2*1.602176634e-19);
    $('wall').value=Math.round((row.x-2.2)/.2);
    val('x',row.x);
    text('size','L = '+n(4*rg/1000,6)+' km');
    for(const k of ['exact','ideal','median'])val(k,row[k]*scale,' eV',7);
    text('backend',backend+t(' · median',' · ortanca'));
    text('spread','32 × '+row.shots+t(' shots per setting. The central 80% of the energies span ',
      ' ölçüm, her ayar için. Enerjilerin ortadaki %80’i ')+n(row.p10*scale,6)+' – '+n(row.p90*scale,6)+t(' eV.',' eV aralığında.'));
    const sigma=at(21.2)?2.2:at(32.7)?.82:at(4297000)?13000:null;
    $('errors').hidden=!sigma;
    if(sigma){
      const a=(m/(m+sigma))**2-1,b=(m/(m-sigma))**2-1;
      const lo=row.p10/row.exact-1, hi=row.p90/row.exact-1;
      const span=max(abs(a),b,abs(lo),abs(hi))*1.07,w=width('errorplot');
      const X=v=>w/2+(w-10)*.5*v/span;
      const signed=v=>(v<0?'−':'+')+pct(abs(v));
      const interval=(l,r,y,color,name)=>label(0,y,name,gray,'start')+
        label(w,y,signed(l)+' / '+signed(r),color,'end')+
        path(5,y+16,w-5,y+16,line,3)+path(X(l),y+16,X(r),y+16,color,8);
      const chart=interval(a,b,15,gold,t('Mass','Kütle'))+interval(lo,hi,70,blue,t('Circuit','Devre'))+
        path(X(0),25,X(0),99,ink)+label(X(0),112,'0');
      display('errorplot',w,116,chart);
      text('range',t('Changing the mass by ±','Kütleyi ±')+n(sigma)+
        t(' M☉ shifts the prediction. Compare that range with the spread across repeated measurements below.',
          ' M☉ değiştirdiğimde öngörü kayıyor. Bu aralığı tekrarlar arasındaki saçılmayla karşılaştır.'));
    }
  }
    // Included inside stellar.js by stellar.cjs. A comparison target can be
  // inspected independently from the user's mass, including a 10 M☉ trial.
  const sourceBands=(()=>{
    const rows=data.bands, byId=new Map(rows.map(d=>[d.id,d]));
    const targets=['v404_486','cyg_221','gaia_15','sgr_220','m87_230'].map(k=>byId.get(k));
    const colors={v404:'#84dfed',cygnus:'#d6b5ff',gaia:'#9bb1c4',sgr:'#8aebae',m87:'#f7a9c5'};
    const pick=$('object'), sample=$('sample');
    const init=new URLSearchParams(location.search);
    let point=byId.get(init.get('record')), mode=init.get('spectrum')==='sed'?'sed':'gap', previous;
    const hz=v=>v<1e-3&&v>=1e-7?n(v*1e6)+' µHz':v<1&&v>=1e-3?n(v*1e3)+' mHz':n(v)+' Hz';
    const state=d=>d.ref==='EF'?t('flare','parlama'):d.ref==='EQ'?t('quiescent','sakin'):'';
    const kind=d=>d.kind==='band'?t('Band flux','Bant akısı'):d.kind==='sed'?'νFν':'Fν';
    function value(d){
      const scale=d.value_unit.startsWith('Jy')?(d.value<.001?1e6:d.value<.1?1e3:1):1;
      const unit=(scale===1e6?'µ':scale===1e3?'m':'')+d.value_unit;
      const err=d.minus==null?'':d.minus===d.plus?' ± '+n(scale*d.plus):' (+'+n(scale*d.plus)+' / −'+n(scale*d.minus)+')';
      return (d.limit?'< ':'')+n(d.value*scale)+err+' '+unit;
    }
    const note={
      H4:t('Observed light from the binary, including the companion. No extinction correction.','İkili sistemden gelen ışığa eşlikçi yıldız da dahil. Sönüm düzeltmesi yok.'),
      H3:t('Chandra power-law fit in quiescence.','Sakin dönemde Chandra verisine yapılan kuvvet yasası uyumu.'),
      F2:t('Mean JCMT measurements. The table gives measurement errors. The paper also discusses calibration accuracy.','JCMT ortalaması ve tablodaki ölçüm hataları. Makale kalibrasyon doğruluğunu ayrıca ele alıyor.'),
      R2:t('RXTE continuum corrected for absorption, excluding the iron line.','RXTE süreklilik akısında soğurma düzeltildi ve demir çizgisi dışarıda bırakıldı.'),
      A:t('3.5σ limit per beam at the binary position.','İkili sistemin konumunda ışın başına 3,5σ üst sınırı.'),
      C1:t('90% upper limit on the absorbed flux.','Soğurma dahil gözlenen akı için %90 üst sınır.'),
      E2:t('April 2017 campaign. The observing windows differ.','Nisan 2017 kampanyasında gözlem zamanları farklı.'),
      EQ:t('Quiescent X-ray bin. The frequency is the bin centre.','Sakin dönemde X ışını ölçümü. Frekans, ölçüm aralığının merkezini gösteriyor.'),
      EF:t('11 April flare. Keep this point separate from the quiescent spectrum.','11 Nisan parlaması. Bu noktayı sakin dönem tayfından ayrı değerlendir.'),
      M:t('Compact component inferred with VLBI, 95% interval.','VLBI ile kestirilen kompakt bileşen için %95 aralık.')
    };
    for(const d of targets)pick.add(new Option(d.name+' · '+n(d.mass_solar,5)+' M☉',d.source));
    const selected=()=>rows.filter(d=>d.source===point.source);
    const tick=i=>'10'+String(i).split('').map(v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[v]).join('');
    function glyph(d,x,y,color,r,err=''){
      let g=d.limit?'<path d="M'+x+' '+(y-3)+'v9m-4 -4l4 4 4 -4" stroke="'+color+'" stroke-width="2" fill="none"/>':
        d.ref==='EF'?'<path d="M'+x+' '+(y-6)+'l6 6 -6 6 -6 -6Z" fill="'+color+'"/>':mark(x,y,r,color);
      const title=d.name+' · '+d.instrument+' · '+d.band+' · '+value(d).replace('<','&lt;');
      if(d===point)g+='<circle cx="'+x+'" cy="'+y+'" r="8" fill="none" stroke="'+ink+'" stroke-width="1.3"/>';
      return '<g data-record="'+d.id+'" class="st-band-dot"><title>'+title+'</title>'+err+g+'</g>';
    }
    function plot(){
      if(!point||root.hidden)return;
      const w=width('band-plot'), compact=w<560, sed=mode==='sed';
      const left=sed?46:compact?10:125, right=w-14, lo=sed?9:Math.min(-6,Math.floor(log10(freq))), hi=sed?19:20;
      const X=nu=>left+(right-left)*(log10(nu)-lo)/(hi-lo);
      const step=Math.ceil((hi-lo)*44/(right-left));
      const pitch=compact?43:32, floor=sed?220:22+pitch*6;
      let g='';
      for(let j=lo;j<=hi;j+=step){
        const x=X(10**j);
        g+=path(x,16,x,floor,line,1)+label(x,floor+18,tick(j),gray,x<20?'start':x>w-22?'end':'middle');
      }
      g+=label((left+right)/2,floor+37,t('Frequency · Hz','Frekans · Hz'));
      if(sed){
        const Y=v=>floor-(floor-26)*(log10(v)+21)/9;
        for(let k=-21;k<=-12;k+=3){
          const y=Y(10**k);
          g+=label(left-8,y+4,tick(k),gray,'end')+path(left,y,right,y,line);
        }
        g+=label(left,10,'νFν  ·  W m⁻²',ink,'start');
        for(const d of [...rows].sort((a,b)=>Number(a===point)-Number(b===point))){
          if(d.kind==='band'||d.value_unit==='Jy/beam')continue;
          const factor=d.kind==='sed'?1:1e-26*d.nu_hz;
          const x=X(d.nu_hz),y=Y(factor*d.value),color=colors[d.source];
          const bars=d.minus==null?'':path(x,Y(factor*(d.value-d.minus)),x,Y(factor*(d.value+d.plus)),color,2);
          g+=glyph(d,x,y,color,4.4,bars);
        }
        $('key').innerHTML=targets.filter(d=>d.source!=='gaia').map(d=>'<span style="color:'+colors[d.source]+'">● '+d.name+'</span>').join('　')+
          t('　◆ flare　↓ upper limit. Vertical bars show published uncertainties. Band integrals and per-beam limits stay in the table.',
            '　◆ parlama　↓ üst sınır. Düşey çizgiler yayımlanmış belirsizlikleri gösterir. Bant integralleri ve ışın başına sınırlar tabloda yer alır.');
      }else{
        const list=[{name:t('Your model','Modelin'),peak_hz:freq,source:null},...targets];
        list.forEach((s,i)=>{
          const y=10+(i+1)*pitch-(compact?6:10),p=X(s.peak_hz);
          const shade=s.source===point.source?blue:ink;
          const caption=i?s.name:n(m,5)+' M☉';
          g+=label(0,compact?y-13:y+4,caption,shade,'start')+path(left,y,right,y,line,1.3);
          if(compact)g+=label(right,y-13,hz(s.peak_hz),gold,'end');
          else g+=label(p+10,y+4,hz(s.peak_hz),gold,'start');
          g+=mark(p,y,4.8,gold);
          for(const d of rows.filter(d=>d.source===s.source).sort((a,b)=>Number(a===point)-Number(b===point))){
            const bar=d.low_hz?path(X(d.low_hz),y,X(d.high_hz),y,blue,4):'';
            g+=glyph(d,X(d.nu_hz),y,blue,3.8,bar);
          }
        });
        $('key').innerHTML='<span style="color:'+gold+'">● '+t('Hawking peak','Hawking tepesi')+'</span>　<span style="color:'+blue+'">● '+
          t('observed frequency　━ band　↓ upper limit　◆ flare','gözlenen frekans　━ bant　↓ üst sınır　◆ parlama')+'</span>　'+
          t('Select a point or use the menus. Close frequencies can overlap.','Bir nokta seç veya menüleri kullan. Yakın frekanslar üst üste gelebilir.');
      }
      display('band-plot',w,floor+45,g);
      $('sed').setAttribute('aria-pressed',String(sed));
      $('gap').setAttribute('aria-pressed',String(!sed));
    }
    function draw(){
      if(previous!==m){
        const match=targets.find(d=>at(d.mass_solar))||(at(10)?targets[0]:null);
        if(!point||(previous!==undefined&&match&&match.source!==point.source))point=match||targets[0];
        previous=m;
      }
      const d=point, group=selected();
      pick.value=d.source;
      if(sample.dataset.for!==d.source){
        sample.replaceChildren(...group.map(r=>new Option([r.instrument,r.band,state(r)].filter(Boolean).join(' · '),r.id)));
        sample.dataset.for=d.source;
      }
      sample.value=d.id;
      const same=at(d.mass_solar);
      $('adopt').disabled=same;
      text('adopt',same?t('Mass selected','Kütle seçili'):t('Use ','Seç · ')+n(d.mass_solar,5)+' M☉');
      text('kind',kind(d)+(d.limit?t(' · upper limit',' · üst sınır'):'')+' · '+d.epoch);
      val('value',d.value);text('value',value(d));
      val('srcpeak',d.peak_hz);text('srcpeak',hz(d.peak_hz));
      val('ratio',d.ratio);text('ratio',n(d.ratio)+' ×');
      const detail=d.kind==='band'?t('The frequency ratio uses the geometric band centre. ','Frekans oranında bandın geometrik merkezi kullanıldı. '):
        d.id==='sgr_220'?t('220 GHz represents the 213–229 GHz mean. ','213–229 GHz ortalamasını 220 GHz ile gösterdim. '):'';
      const other=same?'':t('At your trial mass, the frequency ratio would be ','Seçtiğin deneme kütlesinde frekans oranı ')+n(d.nu_hz/freq)+t('. ', ' olurdu. ');
      text('band-info',detail+other+d.name+t(' model',' modeli')+' · '+(d.low_hz?t('at the lower band edge','bandın alt ucunda'):t('at this frequency','bu frekansta'))+
        ' hν/kT = '+n(d.x_low,3)+t('. The thermal occupation is exponentially suppressed. These observations cannot isolate Hawking photons.',
          '. Isıl doluluk üstel olarak bastırılıyor. Bu gözlemlerle Hawking fotonlarını ayırt edemiyoruz.'));
      text('band-note',note[d.ref]+(d.limit?t(' No detection.',' Sinyal saptanmadı.'):''));
      $('paper').href=d.url;text('paper',d.instrument+' · '+d.epoch+' ↗');
      $('mass-paper').href=d.mass_url;
      text('caption',d.name+' · '+group.length+t(' records',' kayıt'));
      $('band-rows').innerHTML=group.map(r=>'<tr aria-current="'+(r===d)+'"><td><a href="'+r.url+'">'+r.instrument+'</a></td><td>'+r.epoch+' '+state(r)+'</td><td>'+r.band+'</td><td>'+kind(r)+'</td><td>'+value(r).replace('<','&lt;')+'</td><td>'+n(r.ratio)+'</td></tr>').join('');
      plot();
    }
    const a=byId.get('sgr_220'), b=byId.get('cyg_221');
    text('mmresult','Sgr A* · '+value(a)+' (2017)　/　Cygnus X-1 · '+value(b)+' (1998)　≈ '+n(a.value/b.value,3)+' ×  ·  '+
      t('This compares flux densities at Earth in nearby bands. Distances, apertures and source states differ.',
        'Dünya’da yakın bantlarda ölçülen akı yoğunluklarının oranı. Uzaklıklar, aygıtların açısal çözünürlükleri ve gözlem dönemleri farklı.'));
    function use(d){
      point=d;draw();change();
    }
    pick.onchange=()=>use(targets.find(d=>d.source===pick.value));
    sample.onchange=()=>use(byId.get(sample.value));
    $('band-plot').onclick=e=>{
      const hit=e.target.closest('[data-record]');
      if(hit)use(byId.get(hit.dataset.record));
    };
    for(const k of ['sed','gap'])$(k).onclick=()=>{mode=k;plot();change();};
    $('adopt').onclick=()=>{
      const scope=document.getElementById('st-suns')?'#observations ':'';
      document.querySelector(scope+'[data-star="'+point.mass_solar+'"]').click();
    };
    $('bands-csv').onclick=()=>{
      const keys=Object.keys(rows[0]), quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';
      const csv=[keys.join(','),...rows.map(r=>keys.map(k=>quote(r[k])).join(','))].join('\n')+'\n';
      const link=document.createElement('a');
      link.href=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));
      link.download='PHYS400-source-bands.csv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000);
    };
    return {draw,plot,params:p=>{
      if(!root.hidden&&point)p.set('record',point.id);else p.delete('record');
      if(!root.hidden&&mode==='sed')p.set('spectrum','sed');else p.delete('spectrum');
    },reset:()=>{point=previous=undefined;mode='gap';}};
  })();

  let last=null;
  function draw(massKg,row=null,backend=''){
    m=massKg/solar;
    root.hidden=!(m>=.999999999&&Number.isFinite(m));
    if(root.hidden)return;
    temperature=h*c**3/(16*pi*pi*gm*m*1.380649e-23);
    freq=data.w*c**3/(2*pi*gm*m);
    critical=(freq/hzUnit)**2;
    if(row)last=[row,backend];
    $('shell').hidden=!row;
    if(row)shell(row,backend);
    plasma();evidence();quantum();sourceBands.draw();
    $('link').href=(row?'../observatory/':document.getElementById('sk-source')?'lab/':'../lab/')+t('index.html','tr.html')+
      '?mass='+encodeURIComponent(String(massKg))+(row?'#stellar':'#observations');
    text('link',row?t('Open this mass in the observatory','Bu kütleyi gözlemevinde aç'):t('Compare with the four-qubit shell','Dört kübitli kabukla karşılaştır'));
    const next=new URL($('link').href);params(next.searchParams);$('link').href=next.href;
    for(const b of document.querySelectorAll(row?'#observations [data-star]':'[data-star]'))b.setAttribute('aria-pressed',String(at(+b.dataset.star)));
  }
  function redraw(){
    if(!root.hidden){sourceBands.plot();plasma();evidence();quantum();if(last)shell(...last);}
  }
  function params(p){
    sourceBands.params(p);
    for(const [key,value,defaultValue] of [['density',$('ne').value,voyager],['peakShots',$('budget').value,4096]]){
      if(abs(+value-defaultValue)<1e-10)p.delete(key);
      else p.set(key,value);
    }
    return p;
  }
  const u=new URLSearchParams(location.search);
  if(u.has('density')&&Number.isFinite(+u.get('density'))&&+u.get('density')>=-22&&+u.get('density')<=1)$('ne').value=u.get('density');
  if(Object.keys(data.peak).includes(u.get('peakShots')))$('budget').value=u.get('peakShots');
  function change(){
    const next=new URL($('link').href);params(next.searchParams);$('link').href=next.href;
    window.dispatchEvent(new Event('stellarsettings'));
  }
  $('ne').oninput=plasma;$('ne').onchange=change;
  $('dilute').onclick=()=>{$('ne').value=log10(critical)-1;plasma();change();};
  $('voyager').onclick=()=>{$('ne').value=voyager;plasma();change();};
  $('budget').onchange=()=>{$('local').hidden=true;quantum();change();};
  $('run').onclick=()=>{
    const seed=crypto.getRandomValues(new Uint32Array(1))[0],S=+$('budget').value;
    const [v,d]=browserFit(S,seed);
    $('local').hidden=false;
    text('local',t('Local Monte Carlo · seed ','Yerel Monte Carlo · tohum ')+seed+' · VQE '+n(v,6)+
      t(' · direct ',' · doğrudan ')+n(d,6)+t('. This trial is separate from the Aer archive.','. Bu deneme Aer arşivinden ayrı.'));
  };
  $('dl').onclick=()=>{
    const S=+$('budget').value;
    const rows=['trial,mass_solar,frequency_Hz,w,shots_per_setting,bose,ideal,vqe,direct,fitted_pre_readout'];
    data.peak[S].forEach((r,i)=>rows.push([i,m,freq,data.w,S,data.bose,data.ideal,...r].join(',')));
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([rows.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download='thermal-peak-'+S+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1200);
  };
  function reset(){
    sourceBands.reset();
    $('ne').value=voyager;$('budget').value='4096';$('local').hidden=true;
  }
  window.addEventListener('resize',redraw);
  window.Stellar={solar,draw,reset,params,browserFit,bands:data.bands};
})();
