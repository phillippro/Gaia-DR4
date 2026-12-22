"use strict";
const $ = (id) => document.getElementById(id);
const svgNS = "http://www.w3.org/2000/svg";
const states = {
  unknown: ["待盘点", "#27394f"],
  pending: ["待下载", "#374e68"],
  partial: ["部分就绪", "#4886ad"],
  transfer: ["传输批次中", "#4bbaff"],
  reused: ["已复用部分", "#a18bee"],
  verify: ["校验批次中", "#ffab59"],
  checked: ["已验待建", "#7dccd6"],
  index: ["建索引中", "#fae07c"],
  ready: ["索引就绪", "#2eb89f"],
  busy: ["暂缓", "#d3825f"],
  repair: ["需补缺", "#f77485"],
  error: ["需检查", "#ff637a"],
};
const alerts = {
  AUTH: "Globus 授权失效，请在传输节点重新登录。",
  TRANSFER: "传输失败或已取消，请核对原任务。",
  INACTIVE: "任务处于停用状态。",
  POLL: "Globus 状态查询异常。",
  ACCESS: "请核对集合访问权限。",
  DISK: "空间不足，请检查挂载和配额。",
  STOPPED: "下载器已退出或有未验收分区。",
};
const phases = {
  waiting: "等待作业",
  authorization: "核对授权",
  manifests: "获取清单",
  select: "选择试区",
  pilot_transfer: "试区传输",
  md5: "试区校验",
  speed: "测速",
  speed_threshold: "核对测速结果",
  index_and_query: "索引及查询",
  pilot_passed: "试区通过",
  bulk_inventory: "全天盘点",
  capacity: "检查容量",
  bulk_sync: "全天同步",
  bulk_verify: "全天验收",
  bulk_complete: "全天验收完成",
  bulk_incomplete: "部分天区待验收",
  interrupted: "已中断",
  failed: "异常退出",
};
const fmt = (n) => Number(n).toLocaleString("en-US");
const size = (n, html = false) => {
  if (n == null) return "—";
  let v = n,
    k = 0;
  while (v >= 1000 && k < 5) {
    v /= 1000;
    k++;
  }
  const unit = ["B", "kB", "MB", "GB", "TB", "PB"][k];
  return v.toFixed(k ? 2 : 0) + (html ? " <em>" + unit + "</em>" : " " + unit);
};
const clock = (t) => new Date((t + 28800) * 1000).toISOString().slice(11, 19);
const mb = (n) => (n == null ? "—" : n.toFixed(2) + " MB/s");
const ids = {},
  ns = (name, attrs = {}, text) => {
    let e = document.createElementNS(svgNS, name);
    for (const [a, b] of Object.entries(attrs)) e.setAttribute(a, b);
    if (text != null) e.textContent = text;
    return e;
  };
let data,
  geo,
  selected = null,
  mode = "state",
  duration = 3600,
  scale = 1,
  cx = 500,
  cy = 250,
  timer,
  loading = false,
  graph = [];
let key = location.hash.slice(1) || sessionStorage.getItem("dr4-viewer") || "";
if (location.hash) history.replaceState(null, "", location.pathname);
function labels(parent, x, y, text) {
  parent.append(
    ns(
      "text",
      { x, y, "text-anchor": "middle", fill: "#8fa8c0", "font-size": 14 },
      text,
    ),
  );
}
function drawGrid() {
  let grid = $("graticule");
  for (let x = -5; x <= 5; x++) {
    const path = [];
    for (let t = -90; t <= 90; t += 2) {
      let a = (t * Math.PI) / 180;
      path.push([500 + ((500 * x) / 6) * Math.cos(a), 250 + 250 * Math.sin(a)]);
    }
    grid.append(
      ns("path", {
        d: "M" + path.join("L"),
        fill: "none",
        stroke: "#c5e7ff",
        "stroke-opacity": 0.19,
        "stroke-dasharray": "3 4",
      }),
    );
    if (x % 2 === 0)
      labels(grid, 500 + (x * 500) / 6, 516, ((360 - x * 30) % 360) + "°");
  }
  for (let dec = -60; dec <= 60; dec += 30) {
    let a = (dec * Math.PI) / 180,
      t = a;
    for (let i = 0; i < 12; i++)
      t -=
        (2 * t + Math.sin(2 * t) - Math.PI * Math.sin(a)) /
        (2 + 2 * Math.cos(2 * t));
    const h = 250 - 250 * Math.sin(t),
      w = 500 * Math.cos(t);
    grid.append(
      ns("line", {
        x1: 500 - w,
        x2: 500 + w,
        y1: h,
        y2: h,
        stroke: "#c5e7ff",
        "stroke-opacity": dec ? 0.24 : 0.54,
        "stroke-dasharray": dec ? "3 4" : "none",
      }),
    );
    if (dec)
      labels(grid, 500 - w - 25, h + 4, (dec > 0 ? "+" : "") + dec + "°");
  }
}
function makeMap() {
  const paths = document.createDocumentFragment(),
    options = document.createDocumentFragment();
  for (const [id, g] of Object.entries(geo)) {
    const p = ns("path", { d: g[3], "data-r": id });
    ids[id] = p;
    paths.append(p);
    const o = document.createElement("option");
    o.value = id;
    options.append(o);
  }
  $("tiles").append(paths);
  $("regions").append(options);
  drawGrid();
}
const colors = {
  raw: ["#263c54", "#285a83", "#3686c3", "#49bafa", "#98dbff"],
  bright: ["#263c54", "#534b85", "#7466b4", "#9f88ea", "#d6beff"],
  check: ["#263c54", "#256369", "#26897f", "#31bd9e", "#6feec3"],
};
const denom = (id) => geo[id][4];
function classification(r) {
  let [s, a, b, c, , , ix] = data.tiles[r];
  if (mode === "state") return states[s];
  if (mode === "index")
    return ix
      ? states.ready
      : s === "index"
        ? states.index
        : s === "error"
          ? states.error
          : ["未就绪", "#324861"];
  if (s === "unknown") return states.unknown;
  const pct = { raw: a, bright: b, check: c }[mode] / denom(r);
  const i = !pct ? 0 : pct < 0.25 ? 1 : pct < 0.75 ? 2 : pct < 1 ? 3 : 4;
  return [["0%", "不足 25%", "25–74%", "75–99%", "100%"][i], colors[mode][i]];
}
function paint() {
  if (!data || !geo) return;
  const counts = new Map();
  for (const [id, p] of Object.entries(ids)) {
    const [name, color] = classification(id),
      old = counts.get(name);
    counts.set(name, [color, old ? old[1] + 1 : 1]);
    if (p.getAttribute("fill") !== color) p.setAttribute("fill", color);
  }
  const order =
    mode === "state"
      ? Object.values(states).map((x) => x[0])
      : [
          "待盘点",
          "0%",
          "不足 25%",
          "25–74%",
          "75–99%",
          "100%",
          "未就绪",
          "建索引中",
          "索引就绪",
          "需检查",
        ];
  $("legend").innerHTML = order
    .filter((x) => counts.has(x))
    .map((name) => {
      let [col, num] = counts.get(name);
      return (
        '<span><i style="--accent:' +
        col +
        '"></i>' +
        name +
        " <b>" +
        fmt(num) +
        "</b></span>"
      );
    })
    .join("");
  if (mode !== "state" && mode !== "index")
    $("legend").insertAdjacentHTML("beforeend", "<span>按本区分片数</span>");
}
function bar(title, n, max, label, color) {
  return (
    '<div class="bar"><div class="top"><span>' +
    title +
    "</span><b>" +
    label +
    '</b></div><div class="rail"><div style="--accent:' +
    color +
    ";width:" +
    Math.min(100, (n / max) * 100) +
    '%"></div></div></div>'
  );
}
const focusOrder = [
  "error",
  "repair",
  "transfer",
  "verify",
  "index",
  "busy",
  "partial",
  "checked",
  "reused",
];
function attention() {
  const active = Object.keys(data.tiles)
    .filter((r) => focusOrder.includes(data.tiles[r][0]))
    .sort(
      (a, b) =>
        focusOrder.indexOf(data.tiles[a][0]) -
          focusOrder.indexOf(data.tiles[b][0]) || a.localeCompare(b),
    );
  if (!selected)
    selected = data.demo
      ? "801032"
      : active.find((r) => data.tiles[r][0] === "transfer") ||
        active[0] ||
        Object.keys(data.tiles).find((r) => data.tiles[r][0] === "ready") ||
        "801032";
  const list = active.length
    ? active
    : Object.keys(data.tiles)
        .filter((r) => data.tiles[r][0] === "ready")
        .slice(0, 3);
  $("focusCount").textContent = active.length
    ? fmt(active.length) + " 区"
    : list.length
      ? "已建索引示例"
      : "无进行中任务";
  const inner = list
    .map((r) => {
      let [s, , , n] = data.tiles[r];
      return (
        '<button data-focus="' +
        r +
        '">' +
        r +
        '<span style="--accent:' +
        states[s][1] +
        '">' +
        states[s][0] +
        "</span><b>" +
        n +
        "/" +
        denom(r) +
        "</b></button>"
      );
    })
    .join("");
  if (inner !== $("list").dataset.content) {
    let was = $("list").scrollTop;
    $("list").innerHTML = inner;
    $("list").dataset.content = inner;
    $("list").scrollTop = was;
  }
}
function point(id) {
  let [pix, ra, dec] = geo[id];
  let a = (dec * Math.PI) / 180,
    t = a;
  for (let i = 0; i < 10; i++)
    t -=
      (2 * t + Math.sin(2 * t) - Math.PI * Math.sin(a)) /
      (2 + 2 * Math.cos(2 * t));
  return [
    500 - ((500 * (((ra + 180) % 360) - 180)) / 180) * Math.cos(t),
    250 - 250 * Math.sin(t),
  ];
}
function detail() {
  let id = selected,
    [s, a, b, c, x, y, ix] = data.tiles[id],
    n = denom(id),
    [pix, ra, dec, d] = geo[id];
  $("rid").textContent = id;
  $("status").style.setProperty("--accent", states[s][1]);
  $("status").textContent = states[s][0];
  $("geo").innerHTML =
    "<span>NSIDE " +
    2 ** (id.length - 1) +
    " · NESTED " +
    pix +
    "</span><span>中心 " +
    ra.toFixed(2) +
    "°, " +
    (dec > 0 ? "+" : "") +
    dec.toFixed(2) +
    "°</span>";
  $("bars").innerHTML =
    bar("本地原片", a, n, a + " / " + n + "　" + size(x), "#5ebfff") +
    bar("亮星复用", b, n, b + " / " + n + "　" + size(y), "#ac94ff") +
    bar(
      "MD5 通过",
      c,
      n,
      c + " / " + n + "　" + ((c / n) * 100).toFixed(1) + "%",
      "#48dfb9",
    ) +
    bar(
      "SQLite 索引",
      ix,
      1,
      ix ? "已建立" : s === "index" ? "正在建立" : "未就绪",
      ix ? "#48dfb9" : "#ffc870",
    );
  $("note").textContent =
    {
      unknown: "尚无本区盘点记录。",
      transfer: "本区在传输批次中。字节数按整批统计。",
      verify: "正在核验本批文件，通过后更新分片数。",
      index: "正在建立或复核索引，发布后即可按源查询。",
      ready: "已发布分区索引，可按 source_id 查询。",
      busy: "有文件正在写入，本次暂缓。",
      repair: "同名文件校验未通过，等待补缺。",
      error: "请查看接收端告警和下载日志。",
    }[s] || "待补或待核验 " + (n - c) + " 片。下载层按本地已核验原片统计。";
  $("selected").setAttribute("d", d);
  let [u, v] = point(id);
  $("pin").setAttribute("cx", u);
  $("pin").setAttribute("cy", v);
  $("pin").setAttribute("visibility", id.length >= 5 ? "visible" : "hidden");
  document
    .querySelectorAll("[data-focus]")
    .forEach((e) => e.classList.toggle("chosen", e.dataset.focus === id));
}
function view() {
  const w = 1052 / scale,
    h = 544 / scale;
  cx = Math.max(w / 2 - 26, Math.min(1026 - w / 2, cx));
  cy = Math.max(h / 2 - 22, Math.min(522 - h / 2, cy));
  $("map").setAttribute("viewBox", [cx - w / 2, cy - h / 2, w, h].join(" "));
  $("reset").textContent = scale + "×";
  $("pin").setAttribute("r", 7 / scale);
  $("map").style.touchAction = scale > 1 ? "none" : "pan-y";
}
function choose(id, center = false) {
  if (!data || !geo) return;
  $("searchErr").hidden = Object.hasOwn(geo, id);
  if (!$("searchErr").hidden) return;
  selected = id;
  detail();
  if (center) {
    [cx, cy] = point(id);
    if (scale === 1 && id.length >= 5) scale = 4;
    view();
  }
}
function zoom(k) {
  if (!data || !geo) return;
  scale = Math.min(16, Math.max(1, k));
  [cx, cy] = point(selected);
  view();
}
$("plus").onclick = () => zoom(scale * 2);
$("minus").onclick = () => zoom(scale / 2);
$("reset").onclick = () => zoom(1);
$("search").onsubmit = (e) => {
  e.preventDefault();
  choose($("region").value.trim().toUpperCase(), true);
};
$("list").onclick = (e) => {
  let b = e.target.closest("button");
  if (b) choose(b.dataset.focus, true);
};
let drag = null,
  moved = false;
$("map").onpointerdown = (e) => {
  moved = false;
  if (scale > 1) {
    drag = [e.clientX, e.clientY, cx, cy];
    $("map").setPointerCapture(e.pointerId);
  }
};
$("map").onpointerup = (e) => {
  drag = null;
  if (!moved) {
    const id = document.elementFromPoint(e.clientX, e.clientY)?.dataset.r;
    if (id) choose(id);
  }
};
$("map").onpointercancel = () => (drag = null);
$("map").onpointermove = (e) => {
  if (drag) {
    const ux = e.clientX - drag[0],
      uy = e.clientY - drag[1];
    if (Math.abs(ux) + Math.abs(uy) > 3) moved = true;
    if (moved) {
      cx = drag[2] - (ux * 1052) / scale / $("map").clientWidth;
      cy = drag[3] - (uy * 544) / scale / $("map").clientHeight;
      view();
      $("tip").hidden = true;
    }
    return;
  }
  const id = e.target.dataset.r,
    t = $("tip");
  if (!id || !data || e.pointerType === "touch") {
    t.hidden = true;
    return;
  }
  let [s, a, b, c] = data.tiles[id],
    box = $("mapArea").getBoundingClientRect();
  t.textContent =
    id +
    "   ·   " +
    states[s][0] +
    "\n已核验 " +
    c +
    "/" +
    denom(id) +
    "   复用 " +
    b +
    " 片";
  t.hidden = false;
  t.style.left =
    Math.min(box.width - t.offsetWidth, e.clientX - box.left + 12) + "px";
  t.style.top = Math.max(0, e.clientY - box.top - t.offsetHeight - 10) + "px";
};
$("map").onpointerleave = () => ($("tip").hidden = true);
$("map").ondblclick = () => zoom(scale * 2);
function toggles(name, prop, callback) {
  $(name).onclick = (e) => {
    const v = e.target.dataset[prop];
    if (v) {
      $(name)
        .querySelectorAll("button")
        .forEach((b) => b.classList.toggle("on", b === e.target));
      callback(v);
    }
  };
}
toggles("modes", "m", (v) => {
  mode = v;
  paint();
});
toggles("spans", "span", (v) => {
  duration = Number(v);
  drawChart();
});

function drawChart() {
  if (!data) return;
  let svg = $("curve"),
    w = svg.clientWidth,
    h = svg.clientHeight;
  if (w < 50 || h < 30) return;
  const start = data.ts - duration,
    rows = data.series.filter((x) => x[0] >= start && x[0] <= data.ts);
  const max = Math.max(1, ...rows.map((x) => Math.max(x[1] || 0, x[2] || 0)));
  const unit = 10 ** Math.floor(Math.log10(max)),
    limit = Math.ceil(max / (unit / 2)) * (unit / 2);
  const X = (t) => 40 + ((w - 63) * (t - start)) / duration,
    Y = (v) => 8 + (h - 34) * (1 - v / limit);
  svg.replaceChildren();
  const defs = ns("defs"),
    gradient = ns("linearGradient", {
      id: "area",
      x1: "0%",
      x2: "0%",
      y1: "0%",
      y2: "100%",
    });
  gradient.append(
    ns("stop", { offset: "0%", "stop-color": "#48c6ff", "stop-opacity": 0.28 }),
    ns("stop", { offset: "100%", "stop-color": "#48c6ff", "stop-opacity": 0 }),
  );
  defs.append(gradient);
  svg.append(defs);
  const txt = (x, y, s, anchor) =>
    svg.append(
      ns(
        "text",
        { x, y, "text-anchor": anchor, fill: "#8ba4bd", "font-size": 11 },
        s,
      ),
    );
  for (let i = 0; i <= 4; i++) {
    const v = (i * limit) / 4;
    txt(32, Y(v) + 4, +v.toFixed(1), "end");
    svg.append(
      ns("line", {
        x1: 40,
        x2: w - 23,
        y1: Y(v),
        y2: Y(v),
        stroke: "#26394e",
        "stroke-dasharray": "3 3",
      }),
    );
  }
  const nx = w < 500 ? 4 : 6;
  for (let i = 0; i <= nx; i++) {
    let t = start + (duration * i) / nx;
    txt(X(t), h - 5, clock(t).slice(0, 5), "middle");
  }
  graph = rows.map((r) => [X(r[0]), ...r]);
  const last = rows.at(-1);
  $("chartlabels").innerHTML =
    '<span><i style="--accent:#63caff"></i>区间 ' +
    mb(last && data.ts - last[0] < 180 ? last[1] : null) +
    '</span><span><i style="--accent:#ffc570"></i>累计均速 ' +
    mb(data.avg == null ? null : data.avg / 1e6) +
    "</span>";
  for (const k of [2, 3]) {
    let part = [];
    const draw = () => {
      if (!part.length) return;
      let path =
        "M" +
        part.map((x) => x[0].toFixed(1) + "," + Y(x[k]).toFixed(1)).join("L");
      if (k === 2)
        svg.append(
          ns("path", {
            d:
              path +
              "L" +
              part.at(-1)[0] +
              "," +
              Y(0) +
              "L" +
              part[0][0] +
              "," +
              Y(0) +
              "Z",
            fill: "url(#area)",
          }),
        );
      svg.append(
        ns("path", {
          d: path,
          fill: "none",
          stroke: k === 2 ? "#68ceff" : "#ffc570",
          "stroke-width": k === 2 ? 2 : 1.4,
          "stroke-dasharray": k === 2 ? "none" : "6 5",
        }),
      );
      if (part.length === 1)
        svg.append(
          ns("circle", {
            cx: part[0][0],
            cy: Y(part[0][k]),
            r: 2,
            fill: k === 2 ? "#68ceff" : "#ffc570",
          }),
        );
      part = [];
    };
    for (let r of graph) {
      if (r[k] == null || (part.length && r[1] - part.at(-1)[1] > 180)) draw();
      if (r[k] != null) part.push(r);
    }
    draw();
  }
  $("empty").hidden = rows.some((r) => r[1] != null || r[2] != null);
  $("empty").textContent = "等待速度样本 · 需要连续两次有效采样";
}
new ResizeObserver(drawChart).observe($("plot"));
$("curve").onpointermove = (e) => {
  if (!graph.length) return;
  const box = $("plot").getBoundingClientRect(),
    x = e.clientX - box.left,
    t = $("cross");
  let r = graph.reduce((a, b) =>
    Math.abs(a[0] - x) < Math.abs(b[0] - x) ? a : b,
  );
  if (Math.abs(x - r[0]) > 20) {
    t.hidden = true;
    return;
  }
  t.textContent = clock(r[1]) + "\n区间 " + mb(r[2]) + "\n均速 " + mb(r[3]);
  t.hidden = false;
  t.style.left =
    Math.max(0, Math.min(box.width - t.offsetWidth, r[0] + 8)) + "px";
  t.style.top = "3px";
};
$("curve").onpointerleave = () => ($("cross").hidden = true);
function stats() {
  const d = data;
  $("flag").textContent = d.demo
    ? "演示数据"
    : d.stale
      ? "数据过期"
      : d.alert
        ? "需关注"
        : d.complete
          ? "已完成"
          : "实时监控";
  $("flag").style.setProperty(
    "--accent",
    d.demo
      ? "var(--gold)"
      : d.stale || d.alert
        ? "var(--warn)"
        : "var(--green)",
  );
  $("time").textContent = clock(d.ts) + " 更新 · 北京时间";
  $("warn").hidden = !(d.stale || d.alert);
  $("warn").textContent = [
    alerts[d.alert],
    d.stale ? "监控快照过期，请检查下载器与独立监控。已隐藏预计完成时间。" : "",
  ]
    .filter(Boolean)
    .join(" ");
  const n = Object.values(geo).reduce((v, r) => v + r[4], 0);
  $("pct").innerHTML =
    (Math.floor((d.verified / n) * 10000) / 100).toFixed(2) + "<em> %</em>";
  $("prog").textContent = fmt(d.verified) + " / " + fmt(n) + " 片";
  $("total").innerHTML = size(d.transferred, true);
  $("speed").textContent = "平均 " + mb(d.avg == null ? null : d.avg / 1e6);
  $("reuse").innerHTML = size(d.reused, true);
  $("nReuse").textContent =
    fmt(Object.values(d.tiles).reduce((n, t) => n + t[2], 0)) +
    " 个分片直接引用";
  $("eta").textContent = d.complete
    ? "已完成"
    : d.eta
      ? d.eta.slice(5, 16).replace("T", "  ")
      : "暂不估算";
  $("eta").title = d.eta
    ? d.eta.slice(0, 16).replace("T", " ") + " 北京时间"
    : "";
  $("left").textContent =
    d.remaining == null ? "待全天盘点" : "预计待补 " + size(d.remaining);
  const [total, used, free, res] = d.disk;
  const f = total ? (100 * used) / total : 0;
  $("ratio").textContent = f.toFixed(1) + "%";
  $("ring").style.background =
    "conic-gradient(" +
    (free < res ? "var(--warn)" : "var(--green)") +
    " " +
    f +
    "%,#293b51 0)";
  $("space").innerHTML = ["总容量", "已使用", "可用"]
    .map(
      (x, i) =>
        '<div><i style="--accent:' +
        ["#8298ae", "#4ce1bc", "#48637c"][i] +
        '"></i>' +
        x +
        "<b>" +
        size(d.disk[i]) +
        "</b></div>",
    )
    .join("");
  $("reserve").textContent =
    "预留 " + size(res) + "　·　已核验原片 " + size(d.verifiedBytes);
  $("stage").textContent =
    (phases[d.stage] || "待确认") +
    "　/　索引 " +
    fmt(d.indexed) +
    " / " +
    fmt(Object.keys(geo).length) +
    " 区";
  $("fresh").textContent =
    "页面每 " +
    d.interval +
    " 秒更新　·　" +
    (d.demo
      ? "仅供界面演示"
      : d.age == null
        ? "尚无监控快照"
        : "监控采样 " + Math.max(0, d.age) + " 秒前");
  $("logout").hidden = d.demo;
}
async function refresh() {
  if (loading) return;
  clearTimeout(timer);
  loading = true;
  try {
    const r = await fetch("/api/status", {
      headers: key ? { Authorization: "Bearer " + key } : {},
      cache: "no-store",
      signal: AbortSignal.timeout(12000),
    });
    if (r.status === 401) {
      window.epochViewer?.role(false);
      data = null;
      $("dash").hidden = true;
      $("auth").hidden = false;
      $("flag").textContent = "需要口令";
      $("err").textContent = key ? "查看口令无效。" : "";
      sessionStorage.removeItem("dr4-viewer");
      key = "";
      return;
    }
    if (!r.ok) throw Error();
    const next = await r.json();
    next.query = r.headers.get("X-DR4-Query") === "1";
    if (!geo) {
      const g = await fetch("/sky.json", {
        signal: AbortSignal.timeout(20000),
      });
      geo = await g.json();
      makeMap();
    }
    if (key && !next.demo) sessionStorage.setItem("dr4-viewer", key);
    data = next;
    $("auth").hidden = true;
    $("dash").hidden = false;
    window.epochViewer?.role(data.query);
    stats();
    paint();
    attention();
    detail();
    drawChart();
  } catch (e) {
    $("flag").textContent = "等待重连";
    $("flag").style.setProperty("--accent", "var(--warn)");
    $("warn").hidden = false;
    $("warn").textContent =
      "暂时无法刷新，保留最后一次快照。请检查网页服务和 SSH 连接。";
    $("eta").textContent = "暂不估算";
    $("eta").title = "";
    if (!data) {
      $("auth").hidden = false;
      $("err").textContent = "正在等待监控服务，请稍候。";
    }
  } finally {
    loading = false;
  }
  timer = setTimeout(refresh, (data?.interval || 5) * 1000);
}
$("login").onsubmit = (e) => {
  e.preventDefault();
  key = $("token").value.trim();
  $("token").value = "";
  refresh();
};
$("logout").onclick = () => {
  sessionStorage.removeItem("dr4-viewer");
  location.reload();
};
$("reload").onclick = refresh;
document.addEventListener("visibilitychange", () => {
  if (!document.hidden && data) refresh();
});
refresh();
window.addEventListener("hashchange", () => {
  if (!location.hash) return;
  key = location.hash.slice(1);
  history.replaceState(null, "", location.pathname);
  refresh();
});
