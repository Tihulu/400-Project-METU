;(() => {
  const section = document.getElementById("runs");
  if (!section || typeof plots === "undefined") return;
  const get = name => section.querySelector("#ar-" + name);
  const tr = document.documentElement.lang.toLowerCase().startsWith("tr");
  const t = (en, tur) => tr ? tur : en;
  const num = (x, places) => x.toFixed(places).replace(".", tr ? "," : ".");
  const energy = value => value < 1e-4
    ? value.toExponential(2).replace(".", tr ? "," : ".").replace("e-", "e−")
    : num(value, 6);
  const source = get("source"), slider = get("radius"), graph = get("graph");
  const presets = section.querySelectorAll("[data-archive]");
  const png = s => s.startsWith("data:") ? s : "data:image/png;base64," + s;
  if (typeof fitImage === "string") get("fit-image").src = png(fitImage);
  const scale = i => 0.5 * (1 + 25 / i) ** 0.25;
  function show() {
    const k = Number(source.value), d = plots[k], first = 40 - d.xy.length;
    const i = Math.max(first, Math.min(39, Math.round(10 * slider.value)));
    slider.min = String(first / 10);
    slider.value = String(i / 10);
    slider.style.setProperty("--progress", 100 * (i - first) / (39 - first) + "%");
    slider.setAttribute("aria-valuetext", num(i / 10, 1));
    get("position").textContent = num(i / 10, 1);
    const [x, y] = d.xy[i - first];
    let loop = Math.PI / 8;
    for (let j = first; j <= i; j++) loop *= scale(j);
    const ref = Math.PI / 16 * scale(i);
    if (graph.dataset.key !== source.value) {
      graph.width = d.w;
      graph.height = d.h;
      graph.src = png(d.b64);
      graph.dataset.key = source.value;
      graph.alt = source.selectedOptions[0].textContent + t(" · Red VQE estimates and blue reference"," · Kırmızı VQE kestirimleri ve mavi referans");
    }
    get("rule").style.left = 100 * (x + 0.5) / d.w + "%";
    get("pixels").textContent = d.xy.length + t(" points · 1 pixel ≈ ", " nokta · 1 piksel ≈ ") +
      num(d.unit, 5) + t(" energy units", " enerji birimi");
    const observed = (d.zero - y) * d.unit;
    const low = y !== null && d.zero - y < 2;
    get("red").textContent = y === null ? t("Overlap", "Örtüşme") :
      low ? t("Unresolved", "Ayırt edilemiyor") :
      "≈ " + num(observed, d.unit > 0.0045 ? 2 : observed < 0.1 ? 4 : 3);
    get("blue").textContent = energy(ref);
    get("double").textContent = energy(2 * ref);
    get("loop").textContent = energy(loop);
    get("ratio").textContent= y===null || low ? '—' : '≈ '+num(observed/loop,2)+'×';
    let note;
    if (k === 3 || k === 6) {
      note = i === 10
        ? (k === 3
          ? t("Here r = 1 is the tenth point. Nine earlier factors remain in the operator. Choose “Start at 1.0” to remove them.",
              "Burada r = 1 onuncu nokta. Önceki dokuz çarpan operatörde kaldı. Bunların etkisini kaldırmak için “1,0’dan başla” seçeneğini dene.")
          : t("Here r = 1 is the first point. Only the initial doubling remains. Choose “Start at 0.1” to see what the first nine factors change.",
              "Burada r = 1 ilk nokta. Yalnızca katsayıların iki katına çıkarılmasının etkisi var. İlk dokuz çarpanın etkisini görmek için “0,1’den başla” seçeneğini dene."))
        : t("The red statevector estimates track the minimum of the accumulated operator. The blue curve starts from K at every radius.",
            "Kırmızı durum vektörü sonuçları birikimli operatörün minimumunu izliyor. Mavi eğri her yarıçapta K ile başlıyor.");
    } else if (k === 4 || k === 7) {
      note = t("Early in this scan, sampled SLSQP estimates are well above even the minimum of the accumulated operator. Reoptimizing with a statevector closes much of that gap.",
        "Taramanın başında örneklemeli SLSQP sonuçları birikimli operatörün minimumunun da epey üzerinde. Durum vektörüyle yeniden optimizasyon bu farkı büyük ölçüde kapatıyor.");
    } else if (i === 3) {
      note = t("At r = 0.3, the SPSA estimate rises from about 0.374 on Aer to 0.744 after statevector refinement. The first excited energy is 0.742738, but energy alone cannot identify the state.",
        "r = 0,3 için SPSA sonucu Aer’de yaklaşık 0,374 iken durum vektörüyle yeniden optimizasyonda 0,744’e çıkıyor. İlk uyarılmış düzeyin enerjisi 0,742738. Yalnızca enerjiden hangi duruma ulaşıldığını belirleyemeyiz.");
    } else {
      note = t("The sampled SPSA values follow the loop minimum closely. Select “SPSA at r = 0.3” to inspect a point where statevector refinement raised the energy.",
        "Örneklemeli SPSA sonuçları döngü minimumuna yakın. Durum vektörüyle yeniden optimizasyonda enerjinin arttığı noktayı görmek için “r = 0,3’te SPSA” seçeneğini dene.");
    }
    if (y === null) note += t(" The two markers overlap too much here for a reliable reading.",
      " Burada işaretler güvenilir bir sayı okunamayacak kadar örtüşüyor.");
    if (low) note += t(" The image cannot distinguish this red value from zero.",
      " Görselin çözünürlüğü bu kırmızı değeri sıfırdan ayırmaya yetmiyor.");
    get("note").textContent = note;
    presets.forEach(button => button.setAttribute("aria-pressed",
      String(+button.dataset.archive === k && i === (k === 9 ? 3 : k === 4 ? 2 : 10))));
  }
  slider.addEventListener("input", show);
  source.addEventListener("change", show);
  presets.forEach(button => button.addEventListener("click", () => {
    source.value = button.dataset.archive;
    slider.min = "0.1";
    slider.value = source.value === "9" ? "0.3" : source.value === "4" ? "0.2" : "1";
    show();
  }));
  function sample(event) {
    const bounds = graph.getBoundingClientRect(), d = plots[source.value];
    const x = (event.clientX - bounds.left) * d.w / bounds.width;
    const pos = d.xy.reduce((best, point, j) => Math.abs(point[0] - x) <
      Math.abs(d.xy[best][0] - x) ? j : best, 0);
    const radius = (40 - d.xy.length + pos) / 10;
    if (Number(slider.value) !== radius) {
      slider.value = String(radius);
      show();
    }
  }
  graph.addEventListener("pointerdown", event => {
    if (!event.isPrimary || event.button !== 0) return;
    graph.setPointerCapture(event.pointerId);
    sample(event);
  });
  graph.addEventListener("pointermove", event => {
    if (event.buttons && graph.hasPointerCapture(event.pointerId)) sample(event);
  });
  show();
})();
