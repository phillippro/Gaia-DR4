"use strict";
(() => {
  let sid = null,
    result = null,
    inFlight = null,
    scalar = false,
    onlyK = false;
  const form = $("fitForm");
  const fmt = (v, n = 3) => (v == null ? "—" : Number(v.toFixed(n)).toString());
  const fixed = (v, n = 3) => (v == null ? "—" : v.toFixed(n));
  function state(s, bad = false) {
    $("progressA").textContent = s;
    $("progressA").hidden = !s;
    $("progressA").classList.toggle("caution", bad);
  }
  function clear() {
    result = null;
    $("fitResults").hidden = true;
    if (inFlight) {
      inFlight.abort();
      inFlight = null;
    }
    $("runFit").disabled = false;
    state("");
  }
  function defaults() {
    clear();
    form.reset();
    $("holdout").checked = true;
    form.elements.threshold.disabled = false;
  }
  window.fitViewer = {
    reset() {
      clear();
      sid = null;
      $("analysis").hidden = true;
    },
    select(id) {
      defaults();
      sid = id;
      $("analysis").hidden = false;
      $("fitSid").textContent = id;
    },
  };
  $("jumpToFit").onclick = () =>
    $("analysis").scrollIntoView({ block: "start" });
  $("fitDefault").onclick = defaults;
  form.oninput = clear;
  $("holdout").onchange = clear;
  $("fitMode").onchange = () => {
    const mode = $("fitMode").value;
    form.elements.threshold.disabled = mode === "none";
    form.elements.threshold.value = mode === "clip" ? "4" : "2.5";
  };
  form.onsubmit = async (e) => {
    e.preventDefault();
    if (!sid || inFlight) return;
    clear();
    const ctrl = new AbortController();
    inFlight = ctrl;
    const q = new URLSearchParams(new FormData(form));
    q.set("source_id", sid);
    q.set("predict", $("holdout").checked ? "1" : "0");
    if (!q.get("seed")) q.delete("seed");
    $("runFit").disabled = true;
    state("正在拟合五参数、计算周期图并搜索轨道…");
    const timer = setTimeout(() => ctrl.abort(), 120000);
    try {
      const resp = await fetch("/api/analyze?" + q, {
        headers: { Authorization: "Bearer " + key },
        signal: ctrl.signal,
        cache: "no-store",
      });
      if (resp.status === 403 || resp.status === 401) {
        refresh();
        throw Error("需要查询口令，请重新登录。");
      }
      const data = await resp.json().catch(() => null);
      if (!resp.ok || !data)
        throw Error(data?.error || "服务暂时不可用，请稍后重试。");
      if (inFlight !== ctrl || sid !== data.source_id) return;
      result = data;
      state("");
      scalar = false;
      onlyK = false;
      $("fitResults").hidden = false;
      show();
    } catch (e) {
      if (inFlight === ctrl)
        state(
          e.name === "AbortError" ? "分析已超时，请缩小周期范围。" : e.message,
          true,
        );
    } finally {
      clearTimeout(timer);
      if (inFlight === ctrl) {
        $("runFit").disabled = false;
        inFlight = null;
      }
    }
  };
  function statsBox(id, items) {
    $(id).replaceChildren();
    for (const [k, v] of items) {
      const item = document.createElement("div"),
        n = document.createElement("b");
      n.textContent = v;
      item.append(k, n);
      $(id).append(item);
    }
  }
  function show() {
    const d = result,
      k = d.orbit;
    statsBox("fitNumbers", [
      ["过境 · 保留 / 可用 / 原表", d.used + " / " + d.n + " / " + d.original],
      ["有效 AF · 降权 / 剔除", d.af + " · " + d.down + " / " + d.removed],
      ["观测跨度 · 天", fixed(d.span_d, 1)],
      ["五参数 WRMS · mas", fixed(d.wrms, 4)],
      ["含轨道 WRMS · mas", fixed(k?.wrms, 4)],
    ]);
    $("paramA").replaceChildren();
    ["Δα* · mas", "Δδ · mas", "ϖ · mas", "μα* · mas/yr", "μδ · mas/yr"].forEach(
      (label, i) => {
        const row = document.createElement("tr");
        for (const text of [
          label,
          fixed(d.five[i], 4),
          fixed(d.error[i], 4),
          fixed(k?.joint_five[i], 4),
        ])
          row.insertCell().textContent = text;
        $("paramA").append(row);
      },
    );
    $("sampleInfo").textContent =
      "位置相对 ra0、dec0。五参数 χ²/ν = " +
      fixed(d.reduced_chi2, 2) +
      "，未处理离群点时 WRMS = " +
      fixed(d.raw_wrms, 4) +
      " mas。";
    $("bic").textContent = k
      ? "ΔBIC " + (k.delta_bic > 0 ? "+" : "") + fixed(k.delta_bic, 1)
      : "未求解";
    $("bic").classList.toggle("caution", !k || k.delta_bic < 10);
    statsBox(
      "kepVals",
      k
        ? [
            ["周期 P · 天", fixed(k.period_d, 4)],
            ["偏心率 e", fixed(k.ecc)],
            ["光心半长轴 · mas", fixed(k.a_mas, 4)],
            ["倾角 i", fixed(k.i_deg, 2) + "°"],
            ["节点 Ω", fixed(k.node_deg, 2) + "°"],
            ["近心角 ω", fixed(k.omega_deg, 2) + "°"],
          ]
        : [],
    );
    $("orbitDesc").textContent = k
      ? "近心时刻 " +
        fixed(k.peri_tcb_days, 3) +
        " d（自 J2010.0 起），覆盖 " +
        fixed(k.cycles, 2) +
        " 周。纯天测的节点有 180° 歧义。"
      : "请检查观测数量和周期范围。";
    const h = d.holdout;
    $("predictionA").hidden = !h;
    if (h) {
      $("predictionA").classList.toggle(
        "caution",
        !!h.message || h.test_rms_orbit_mas >= h.test_rms_5p_mas,
      );
      $("predictionA").textContent =
        h.message ||
        "时间留出检验　前 " +
          h.n_train +
          " 次拟合 P = " +
          fixed(h.train_period_d, 3) +
          " d，后 " +
          h.n_test +
          " 次预测 RMS　五参数 " +
          fixed(h.test_rms_5p_mas, 4) +
          " → 含轨道 " +
          fixed(h.test_rms_orbit_mas, 4) +
          " mas" +
          (h.constrained ? "（使用指定初值）" : "") +
          (h.test_rms_orbit_mas >= h.test_rms_5p_mas
            ? "。轨道未改善预测。"
            : "");
    }
    $("flagsA").textContent = d.warnings.join(" ");
    $("pgSection").hidden = !d.periodogram.length;
    $("resK").disabled = !k;
    $("savePower").disabled = $("svgP").disabled = !d.periodogram.length;
    $("fitInterpret").textContent =
      "ΔBIC = BIC₅ − BIC轨道，仅用于初筛。过境权重固定，不含搜索试次或完整相关噪声校正。天测投影谱联合重拟合五参数，标量谱用于对照。点选峰值可填入轨道初值，重新运行后生效。";
    const flagged = d.rows.filter((r) => r[5] < 0.999999);
    $("outlierList").textContent = flagged.length
      ? flagged
          .map(
            (r) =>
              "过境 " +
              r[0] +
              " · " +
              fixed(r[1], 3) +
              " d · 五参数残差 " +
              fixed(r[6], 4) +
              " mas · " +
              (r[5] === 0 ? "已剔除" : "权重系数 " + fixed(r[5], 4)),
          )
          .join("\n")
      : "没有降权或剔除的过境。";
    $("altPeriods").textContent =
      "其他局部解　" +
      (k?.alternatives
        ?.map(
          (x) =>
            fixed(x.period_d, 3) + " d（Δχ² " + fixed(x.delta_chi2, 2) + "）",
        )
        .join("，") || "无") +
      (h?.train_warnings?.length
        ? "\n前段训练集提示　" + h.train_warnings.join(" ")
        : "");
    $("orbitDetail").open = false;
    draw();
  }
  function download(name, content, type) {
    if (!result) return;
    const link = document.createElement("a");
    link.href = URL.createObjectURL(new Blob([content], { type }));
    link.download = "GaiaDR4_" + sid + "_" + name;
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(link.href), 20000);
  }
  $("saveFit").onclick = () =>
    download("fit.json", JSON.stringify(result, null, 2), "application/json");
  function csv(name, fields, rows) {
    download(
      name,
      [fields, ...rows].map((r) => r.join(",")).join("\r\n") + "\r\n",
      "text/csv;charset=utf-8",
    );
  }
  $("saveRes").onclick = () =>
    csv(
      "residuals.csv",
      ["source_id", ...result.columns],
      result.rows.map((r) => [sid, ...r]),
    );
  $("savePower").onclick = () =>
    csv(
      "periods.csv",
      ["period_d", "astrometric_power", "residual_power"],
      result.periodogram,
    );
  for (const k of ["R", "P"])
    $("svg" + k).onclick = () =>
      download(
        (k === "R" ? "residuals" : scalar ? "scalar" : "astrometric") + ".svg",
        new XMLSerializer().serializeToString($(k.toLowerCase() + "Graph")),
        "image/svg+xml",
      );
  function seed(p) {
    $("startP").value = p.toFixed(6);
    state(
      "已填入 " +
        fixed(p, 5) +
        " 天。下方仍是上一轮结果，点“运行分析”对该峰作局部拟合。",
    );
    $("startP").focus({ preventScroll: true });
    $("analysis").scrollIntoView({ block: "start" });
  }
  function draw() {
    if (!result || $("analysis").hidden || !$("rGraph").clientWidth) return;
    for (const [id, v] of [
      ["resBoth", !onlyK],
      ["resK", onlyK],
      ["classicP", scalar],
      ["projP", !scalar],
    ]) {
      $(id).classList.toggle("on", v);
      $(id).setAttribute("aria-pressed", String(v));
    }
    $("keyResid").children[0].hidden = onlyK;
    $("keyResid").children[1].hidden = !result.orbit;
    plot(false);
    if (!result.periodogram.length) return;
    $("peaksA").replaceChildren();
    const peaks = scalar ? result.scalar_peaks : result.projected_peaks;
    peaks.slice(0, 4).forEach((p) => {
      const b = document.createElement("button");
      b.textContent = fmt(p.period_d, 2) + " d";
      b.title = "功率 " + fixed(p.power) + " · 以此为初值";
      b.onclick = () => seed(p.period_d);
      $("peaksA").append(b);
    });
    plot(true);
  }
  $("resBoth").onclick = () => {
    onlyK = false;
    draw();
  };
  $("resK").onclick = () => {
    onlyK = true;
    draw();
  };
  $("projP").onclick = () => {
    scalar = false;
    draw();
  };
  $("classicP").onclick = () => {
    scalar = true;
    draw();
  };
  new ResizeObserver(draw).observe($("rGraph"));
  function plot(pg) {
    const svg = $(pg ? "pGraph" : "rGraph"),
      tip = $(pg ? "tipP" : "tipR"),
      w = svg.clientWidth,
      h = svg.clientHeight;
    if (!w || !h) return;
    tip.hidden = true;
    svg.replaceChildren();
    svg.setAttribute("viewBox", "0 0 " + w + " " + h);
    svg.setAttribute("width", w);
    svg.setAttribute("height", h);
    const add = (tag, attrs, text) => {
      let v = document.createElementNS("http://www.w3.org/2000/svg", tag);
      for (const [k, x] of Object.entries(attrs)) v.setAttribute(k, x);
      if (text != null) v.textContent = text;
      svg.append(v);
      return v;
    };
    const txt = (x, y, v, anchor = "middle", color = "#a2b7cd", size = 11) =>
      add(
        "text",
        {
          x,
          y,
          "text-anchor": anchor,
          fill: color,
          "font-size": size,
          "font-family": "sans-serif",
        },
        v,
      );
    const line = (x1, y1, x2, y2, stroke = "#253b51", d = "") =>
      add("line", {
        x1,
        y1,
        x2,
        y2,
        stroke,
        "stroke-width": 1,
        "stroke-dasharray": d,
      });
    add("rect", { width: w, height: h, fill: "#0b1624" });
    const L = 48,
      R = w - 16,
      T = 36,
      B = h - 45;
    const d = result;
    const rows = pg ? d.periodogram : d.rows;
    const i = scalar ? 2 : 1;
    let xmin, xmax, ymin, ymax;
    if (pg) {
      xmin = Math.log10(d.config.pmin);
      xmax = Math.log10(d.config.pmax);
      ymin = 0;
      ymax = Math.min(
        1,
        Math.max(
          0.05,
          Math.ceil(1.06 * Math.max(...rows.map((r) => r[i])) * 20) / 20,
        ),
      );
    } else {
      const pad = Math.max(1, (rows.at(-1)[1] - rows[0][1]) * 0.04);
      xmin = rows[0][1] - pad;
      xmax = rows.at(-1)[1] + pad;
      ymax =
        1.1 *
        Math.max(
          0.001,
          ...rows.map(
            (r) =>
              Math.max(onlyK ? 0 : Math.abs(r[6]), Math.abs(r[7] || 0)) + r[4],
          ),
        );
      ymin = -ymax;
    }
    const X = (x) => L + ((x - xmin) / (xmax - xmin)) * (R - L),
      Y = (y) => B - ((y - ymin) / (ymax - ymin)) * (B - T);
    const label = pg
      ? scalar
        ? "Residual LS"
        : "Astrometric LS"
      : onlyK
        ? "Orbit (mas)"
        : "5p / Orbit (mas)";
    txt(
      4,
      16,
      "DR4 " + sid + "  ·  " + label,
      "start",
      "#b6cde5",
      w < 355 ? 10 : 11,
    );
    for (let j = 0; j <= 4; j++) {
      const v = ymin + ((ymax - ymin) * j) / 4;
      line(L, Y(v), R, Y(v), v === 0 ? "#66809a" : "#253b51");
      txt(
        L - 7,
        Y(v) + 4,
        Math.abs(v) < 1e-12 ? "0" : Number(v.toPrecision(3)),
        "end",
      );
    }
    let ticks = [];
    if (pg) {
      for (let p = 0.1; p <= 10000; p *= 10)
        for (let v of [1, 2, 5]) {
          const x = Math.log10(p * v);
          if (x >= xmin - 1e-8 && x <= xmax + 1e-8) ticks.push(x);
        }
      if (ticks.length < 2) ticks = [xmin, (xmin + xmax) / 2, xmax];
    } else {
      const dx = (xmax - xmin) / (w < 400 ? 3 : 6);
      const step = [1, 2, 2.5, 5, 10]
        .map((k) => k * 10 ** Math.floor(Math.log10(dx)))
        .find((k) => k >= dx);
      for (
        let v = Math.ceil(xmin / step) * step;
        v <= xmax && ticks.length < 16;
        v += step
      )
        ticks.push(v);
    }
    let last = -100;
    for (const x of ticks) {
      if (X(x) - last < 50) continue;
      last = X(x);
      line(X(x), T, X(x), B, "#1e3347");
      txt(X(x), B + 17, pg ? Number((10 ** x).toPrecision(4)) : fmt(x, 2));
    }
    txt(
      (L + R) / 2,
      h - 6,
      pg ? "周期 · 天（对数刻度）" : "质心 TCB · 自 J2010.0 起的天数",
    );
    const points = [];
    if (pg) {
      const coords = rows.map((r) => [X(Math.log10(r[0])), Y(r[i])]);
      const path =
        "M" +
        coords.map(([x, y]) => x.toFixed(2) + "," + y.toFixed(2)).join("L");
      add("path", {
        d: path,
        fill: "none",
        stroke: scalar ? "#ad93ff" : "#4ce1bc",
        "stroke-width": 1.45,
      });
      const peaks = scalar ? d.scalar_peaks : d.projected_peaks;
      if (peaks.length) {
        const p = peaks[0],
          x = X(Math.log10(p.period_d)),
          y = Y(p.power);
        add("circle", { cx: x, cy: y, r: 4, fill: "#ffcb71" });
        txt(
          Math.min(R - 34, Math.max(L + 40, x)),
          Math.max(30, y - 8),
          fmt(p.period_d, 3) + " d",
          "middle",
          "#ffcb71",
        );
      }
      rows.forEach((r, j) => points.push([coords[j][0], coords[j][1], r]));
    } else {
      for (const r of rows) {
        const x = X(r[1]),
          warn = r[5] < 0.999999;
        for (const k of [6, 7]) {
          if ((k === 6 && onlyK) || r[k] == null) continue;
          const color = warn ? "#ffc570" : k === 6 ? "#5ebfff" : "#4ce1bc";
          line(x, Y(r[k] - r[4]), x, Y(r[k] + r[4]), color + "77");
          add("circle", {
            cx: x,
            cy: Y(r[k]),
            r: warn ? 4 : 2.6,
            fill: r[5] === 0 ? "#0b1624" : color,
            stroke: color,
            "stroke-width": 0.8,
          });
          points.push([x, Y(r[k]), r]);
        }
      }
    }
    const nearest = (ev) => {
      const rect = svg.getBoundingClientRect(),
        x = ev.clientX - rect.left,
        y = ev.clientY - rect.top;
      let best = pg ? 100 : 250,
        id = null;
      for (const [ax, ay, r] of points) {
        const dd = (ax - x) ** 2 + (pg ? 0 : (ay - y) ** 2);
        if (dd < best) {
          id = r;
          best = dd;
        }
      }
      return id;
    };
    svg.onpointermove = (ev) => {
      const r = nearest(ev);
      tip.hidden = !r;
      if (!r) return;
      tip.textContent = pg
        ? fixed(r[0], 4) + " 天 · 功率 " + fixed(r[i], 5)
        : "过境 " +
          r[0] +
          "\nTCB " +
          fixed(r[1], 5) +
          " d · " +
          r[2] +
          " AF\n五参数 " +
          fixed(r[6], 4) +
          " mas\n含轨道 " +
          fixed(r[7], 4) +
          " mas\n误差 " +
          fixed(r[4], 4) +
          " mas · 权重系数 " +
          fixed(r[5], 3);
      tip.style.left =
        ev.clientX - svg.getBoundingClientRect().left > w / 2
          ? "5px"
          : Math.max(0, w - tip.offsetWidth - 5) + "px";
    };
    svg.onpointerleave = () => (tip.hidden = true);
    svg.onclick = (ev) => {
      const r = nearest(ev);
      if (pg && r) seed(r[0]);
    };
  }
})();
