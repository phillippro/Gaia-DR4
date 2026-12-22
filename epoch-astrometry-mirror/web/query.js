"use strict";
(() => {
  let role = false,
    cone = false,
    agg = false,
    busy = false,
    target = null,
    epoch = 0,
    windowX = null,
    drawn = [],
    drag = null,
    extent = null;
  const cv = $("alPlot"),
    ctx = cv.getContext("2d"),
    hint = $("pointTip");
  const unit = (x, d = 3) => (x == null ? "—" : x.toFixed(d));
  const mark = (id, cls, on) => {
    $(id).classList.toggle(cls, on);
    $(id).setAttribute("aria-pressed", String(on));
  };
  function tab(first) {
    $("targets").hidden = !first;
    $("monitorPanel").hidden = first;
    mark("targetTab", "active", first);
    mark("skyTab", "active", !first);
    if (first) render();
  }
  $("targetTab").onclick = () => tab(true);
  $("skyTab").onclick = () => tab(false);
  window.epochViewer = {
    role(allowed) {
      $("coverage").textContent =
        "已索引 " +
        (data?.indexed || 0).toLocaleString("en-US") +
        " / 1,788 区";
      if (allowed === role) return;
      role = allowed;
      $("views").hidden = !role;
      if (!role) {
        epoch++;
        target = null;
        window.fitViewer?.reset();
        $("results").replaceChildren();
        $("matches").hidden = true;
        $("star").hidden = true;
        $("introQ").hidden = false;
        $("targetForm").reset();
        message("");
      }
      tab(role);
    },
  };
  function method(byPosition) {
    cone = byPosition;
    $("idInput").hidden = cone;
    $("position").hidden = !cone;
    for (const id of ["ra", "dec", "radius"]) $(id).disabled = !cone;
    $("sid").disabled = cone;
    mark("byCone", "on", cone);
    mark("byId", "on", !cone);
    $("qHint").textContent = cone
      ? "ICRS 坐标，按 ra0、dec0 搜索。半径 0.01–60 角秒。高自行源请先归算坐标，服务不自动传播自行。"
      : "输入 DR4 编号，保留全部数字。示例来自 801032 区，需要本地已发布该区的索引。";
    $("matches").hidden = true;
    message("");
  }
  method(false);
  $("byId").onclick = () => method(false);
  $("byCone").onclick = () => method(true);
  $("example").onclick = () => {
    if (cone) {
      $("ra").value = "69.26450874";
      $("dec").value = "-70.86756367";
      $("radius").value = "5";
    } else $("sid").value = "4655596290893910272";
  };
  function message(text, bad = false) {
    $("qMsg").textContent = text;
    $("qMsg").hidden = !text;
    $("qMsg").classList.toggle("problem", bad);
  }
  function save(blob, name) {
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = name;
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
  }
  async function get(route, args, blob = false) {
    const r = await fetch("/api/" + route + "?" + new URLSearchParams(args), {
      headers: { Authorization: "Bearer " + key },
      cache: "no-store",
      signal: AbortSignal.timeout(120000),
    });
    if (r.status === 401 || r.status === 403) {
      refresh();
      throw Error("查询口令已经失效或没有权限，请重新进入。");
    }
    if (!r.ok) {
      let x = await r.json().catch(() => null);
      throw Error(x?.error || "服务暂时不可用，请检查索引和 SSH 隧道。");
    }
    return blob ? r.blob() : r.json();
  }
  async function run(text, op) {
    if (busy || !role) return;
    busy = true;
    const id = epoch;
    const btns = document.querySelectorAll(
      "#targets button:not(#resetQ):not(#perCcd):not(#perTransit)",
    );
    btns.forEach((b) => (b.disabled = true));
    message(text);
    try {
      const done = await op();
      if (id === epoch && role) {
        message("");
        done();
      }
    } catch (e) {
      if (id === epoch)
        message(
          e.name === "TimeoutError"
            ? "查询超时，请核对存储挂载或稍后再试。"
            : e.name === "TypeError"
              ? "读取失败，请检查 SSH 连接。"
              : e.message,
          true,
        );
    } finally {
      busy = false;
      btns.forEach((b) => (b.disabled = false));
    }
  }
  function showList(res) {
    $("matches").hidden = false;
    $("matches").open = true;
    $("summary").textContent =
      "半径 " +
      res.radius +
      "″ 内找到 " +
      res.count +
      " 个源" +
      (res.count > 50 ? "，显示最近 50 个" : "") +
      (res.count ? " · 点击编号查看" : "");
    const warns = [];
    if (res.missing.length)
      warns.push("部分邻区尚未就绪，结果仅覆盖已索引天区。");
    if (res.failed.length)
      warns.push("以下分区读取失败，结果可能不完整：" + res.failed.join("、"));
    if (!res.scanned.length) warns.push("此处尚无可查询的索引。");
    $("incomplete").textContent = warns.join(" ");
    $("incomplete").hidden = !warns.length;
    const rows = $("results");
    rows.replaceChildren();
    $("scrollTable").hidden = !res.count;
    for (const hit of res.hits) {
      const tr = document.createElement("tr"),
        button = document.createElement("button");
      button.textContent = hit.source_id;
      button.onclick = () => loadTarget(hit.source_id);
      tr.insertCell().append(button);
      for (let v of [
        unit(hit.sep, 4),
        unit(hit.ra, 8),
        unit(hit.dec, 8),
        unit(hit.g),
        hit.transits,
        hit.region,
      ])
        tr.insertCell().textContent = v;
      rows.append(tr);
    }
  }
  function clearTarget() {
    window.fitViewer?.reset();
    target = null;
    $("star").hidden = true;
    $("introQ").hidden = false;
    windowX = null;
    drawn = [];
    hint.hidden = true;
  }
  $("targetForm").onsubmit = (e) => {
    e.preventDefault();
    if (busy) return;
    clearTarget();
    $("matches").hidden = true;
    if (cone) {
      run("正在查找搜索半径内的天测源…", async () => {
        const res = await get("cone", {
          ra: $("ra").value.trim(),
          dec: $("dec").value.trim(),
          radius: $("radius").value.trim(),
        });
        return () => showList(res);
      });
    } else loadTarget($("sid").value.trim());
  };
  function loadTarget(sid) {
    if (busy) return;
    if (!/^[0-9]{1,19}$/.test(sid)) {
      message("请输入完整的 DR4 source_id，不能使用小数或科学计数法。", true);
      return;
    }
    clearTarget();
    run("正在核对索引并读取天测原片…", async () => {
      const t = await get("epochs", { source_id: sid });
      return () => {
        target = t;
        window.fitViewer?.select(t.source_id);
        $("sid").value = t.source_id;
        $("matches").open = false;
        $("star").hidden = false;
        $("introQ").hidden = true;
        $("sourceNum").textContent = t.source_id;
        const cat = t.catalogs;
        const mini = (x) =>
          x?.period_d ? x.period_d.toFixed(4) + " 天" : "无可比解";
        $("catMini").textContent =
          cat?.status === "covered"
            ? "DR4 编号精确匹配　·　NSS  " +
              (cat.ambiguous ? "多解" : mini(cat.nss)) +
              "　·　OpenOrbit v2.4  " +
              (cat.oo ? mini(cat.oo) : "未收录") +
              "　｜　运行分析后对照轨道"
            : cat?.status === "error"
              ? "星表缓存异常，原始时序仍可用。"
              : "本区星表尚未缓存。";
        $("regionId").textContent = "GAIA DR4  /  " + t.region;
        $("facts").replaceChildren();
        for (const [k, v] of [
          ["赤经 ra0 · °", unit(t.ra, 8)],
          ["赤纬 dec0 · °", unit(t.dec, 8)],
          ["平均 G · mag", unit(t.g)],
          ["过境记录", t.transits],
          ["有效 AL / CCD 槽位", t.points.length + " / " + t.slots],
        ]) {
          const span = document.createElement("span"),
            b = document.createElement("b");
          span.textContent = k;
          b.textContent = v;
          span.append(b);
          $("facts").append(span);
        }
        $("usedQ").checked = false;
        $("uncertQ").checked = true;
        setMode(false);
        if (innerWidth < 700) $("star").scrollIntoView({ block: "start" });
      };
    });
  }
  document.querySelectorAll("[data-export]").forEach(
    (b) =>
      (b.onclick = () => {
        if (!target) return;
        const format = b.dataset.export,
          id = target.source_id;
        run("准备单源 " + format.toUpperCase() + " 文件…", async () => {
          const x = await get("epochs", { source_id: id, format }, true);
          return () =>
            save(
              x,
              "GaiaDR4_" + id + (format === "csv" ? "_ccd.csv" : ".parquet"),
            );
        });
      }),
  );
  const median = (xs) => {
    xs.sort((a, b) => a - b);
    const i = xs.length >> 1;
    return xs.length % 2 ? xs[i] : (xs[i - 1] + xs[i]) / 2;
  };
  function values() {
    const use = $("usedQ").checked;
    let rows = target.points.filter((r) => !use || r[3] === true);
    if (agg) {
      const groups = new Map();
      for (const p of rows) {
        if (!groups.has(p[4])) groups.set(p[4], []);
        groups.get(p[4]).push(p);
      }
      rows = Array.from(groups, ([id, list]) => [
        median(list.map((x) => x[0])),
        median(list.map((x) => x[1])),
        null,
        null,
        id,
        list.length,
      ]);
    }
    return rows;
  }
  function setMode(isTransit) {
    agg = isTransit;
    mark("perCcd", "on", !agg);
    mark("perTransit", "on", agg);
    $("uncertQ").disabled = agg;
    render();
  }
  $("usedQ").onchange = $("uncertQ").onchange = () => render();
  $("perCcd").onclick = () => setMode(false);
  $("perTransit").onclick = () => setMode(true);
  $("resetQ").onclick = () => {
    windowX = null;
    render();
  };
  const col = (p) => (agg ? "#8abaff" : p[3] === true ? "#4ce1bc" : "#ffb66b");
  function render() {
    if (!target || !role || !cv.clientWidth) return;
    const w = cv.clientWidth,
      h = cv.clientHeight,
      scaled = Math.max(2, window.devicePixelRatio || 1);
    cv.width = w * scaled;
    cv.height = h * scaled;
    ctx.scale(scaled, scaled);
    ctx.fillStyle = "#0c1624";
    ctx.fillRect(0, 0, w, h);
    const rows = values().filter(
      (p) => !windowX || (p[0] >= windowX[0] && p[0] <= windowX[1]),
    );
    const used = rows.filter((x) => x[3] === true).length;
    $("legendQ").replaceChildren();
    function legend(c, s) {
      let v = document.createElement("span"),
        dot = document.createElement("i");
      dot.style.color = c;
      v.append(dot, s);
      $("legendQ").append(v);
    }
    if (agg) legend("#8abaff", rows.length + " 次过境中位数");
    else {
      legend("#4ce1bc", "AGIS 采用 " + used + " 点");
      if (!$("usedQ").checked)
        legend("#ffb66b", "未采用或未知 " + (rows.length - used) + " 点");
    }
    $("explain").textContent =
      (agg
        ? "每次过境取有效 CCD 时间和 AL 的中位数，不估计误差。"
        : "误差棒采用原表 centroid_pos_error_al，不含源额外噪声。") +
      "AL 是局部切平面的沿扫描位置，未减去天测模型。横向拖选可放大。图中筛选仅影响显示，文件保留全部记录。";
    drawn = [];
    extent = null;
    hint.hidden = true;
    const write = (s, x, y, align = "center", size = 12, color = "#9eb6cb") => {
      ctx.fillStyle = color;
      ctx.font = size + 'px "Noto Sans CJK SC", sans-serif';
      ctx.textAlign = align;
      ctx.fillText(s, x, y);
    };
    const line = (x, y, u, v, color, width = 1) => {
      ctx.beginPath();
      ctx.moveTo(x, y);
      ctx.lineTo(u, v);
      ctx.strokeStyle = color;
      ctx.lineWidth = width;
      ctx.stroke();
    };
    write(
      "DR4 " +
        target.source_id +
        "   ·   AL (mas)" +
        (w > 550
          ? (agg ? "   ·   Transit median" : "   ·   CCD") +
            ($("usedQ").checked ? "   ·   AGIS only" : "")
          : ""),
      14,
      22,
      "left",
      12,
      "#bdd1e3",
    );
    if (w > 660 && !agg) {
      write("●  AGIS 采用", w - 230, 22, "left", 12, "#4ce1bc");
      if (!$("usedQ").checked)
        write("●  未采用或未知", w - 117, 22, "left", 12, "#ffb66b");
    }
    if (!rows.length) {
      write(
        windowX ? "选区内没有测量，请重置范围" : "没有符合条件的有效 AL 测量",
        w / 2,
        h / 2,
      );
      return;
    }
    const err = (p) => (!agg && $("uncertQ").checked && p[2] > 0 ? p[2] : 0);
    let x0 = Infinity,
      x1 = -Infinity,
      y0 = Infinity,
      y1 = -Infinity;
    for (const p of rows) {
      x0 = Math.min(x0, p[0]);
      x1 = Math.max(x1, p[0]);
      y0 = Math.min(y0, p[1] - err(p));
      y1 = Math.max(y1, p[1] + err(p));
    }
    if (windowX) [x0, x1] = windowX;
    else {
      const dx = (x1 - x0) * 0.025 || 0.5;
      x0 -= dx;
      x1 += dx;
    }
    const dy = (y1 - y0) * 0.08 || 1;
    y0 -= dy;
    y1 += dy;
    const l = w < 500 ? 52 : 67,
      r = w - 25,
      b = h - 56,
      t = 40;
    const X = (x) => l + ((x - x0) / (x1 - x0)) * (r - l),
      Y = (y) => b - ((y - y0) / (y1 - y0)) * (b - t);
    extent = [x0, x1, l, r, t, b];
    function nice(s) {
      const exp = 10 ** Math.floor(Math.log10(s));
      return [1, 2, 2.5, 5, 10].find((k) => k * exp >= s) * exp;
    }
    const dx = nice((x1 - x0) / (w < 500 ? 3 : 9)),
      ys = nice((y1 - y0) / 6);
    for (let j = 0; j < 16; j++) {
      const x = (Math.ceil(x0 / dx) + j) * dx;
      if (x > x1) break;
      line(X(x), t, X(x), b, "#203249");
      write(
        x.toFixed(
          Number.isInteger(dx)
            ? 0
            : Math.max(1, Math.ceil(-Math.log10(dx)) + 1),
        ),
        X(x),
        b + 21,
      );
    }
    for (let j = 0; j < 16; j++) {
      const y = (Math.ceil(y0 / ys) + j) * ys;
      if (y > y1) break;
      line(l, Y(y), r, Y(y), y === 0 ? "#5d7997" : "#263951");
      write(Number(y.toPrecision(4)).toString(), l - 9, Y(y) + 4, "right", 11);
    }
    write("TCB  ·  自 J2010.0 起的天数", (w + l - 25) / 2, h - 9);
    drawn = rows.map((row) => ({ row, x: X(row[0]), y: Y(row[1]) }));
    for (const { row: p, x } of drawn) {
      if (err(p))
        line(x, Y(p[1] + err(p)), x, Y(p[1] - err(p)), col(p) + "66", 1.1);
    }
    for (const { row: p, x, y } of drawn) {
      ctx.fillStyle = col(p);
      ctx.beginPath();
      ctx.arc(x, y, agg ? 3.3 : 2.15, 0, 2 * Math.PI);
      ctx.fill();
    }
    if (drag) {
      ctx.fillStyle = "#60bbff38";
      ctx.fillRect(drag[0], t, drag[1] - drag[0], b - t);
    }
  }
  function tip(x, y) {
    let best = 225,
      p = null;
    for (const d of drawn) {
      let dist = (d.x - x) ** 2 + (d.y - y) ** 2;
      if (dist < best) {
        p = d.row;
        best = dist;
      }
    }
    hint.hidden = !p;
    if (!p) return;
    hint.textContent =
      "TCB  " +
      unit(p[0], 7) +
      " d\nAL  " +
      unit(p[1], 4) +
      (p[2] > 0 ? " ± " + unit(p[2], 4) : "") +
      " mas\n过境 " +
      p[4] +
      "\n" +
      (agg
        ? "有效 CCD " + p[5]
        : "CCD [" +
          p[5] +
          "] · 扫描角 " +
          unit(p[6], 2) +
          "°\nAGIS " +
          (p[3] === true ? "采用" : p[3] === false ? "未采用" : "未知") +
          " · 标记 " +
          (p[7] ?? "—"));
    hint.style.left =
      Math.max(0, Math.min(x + 10, cv.clientWidth - hint.offsetWidth - 4)) +
      "px";
    hint.style.top =
      Math.max(3, Math.min(y + 12, cv.clientHeight - hint.offsetHeight - 4)) +
      "px";
  }
  cv.onpointermove = (e) => {
    if (drag) {
      drag[1] = e.offsetX;
      render();
    } else tip(e.offsetX, e.offsetY);
  };
  cv.onpointerdown = (e) => {
    if (extent && e.button === 0) {
      drag = [e.offsetX, e.offsetX];
      cv.setPointerCapture(e.pointerId);
    }
  };
  cv.onpointerup = (e) => {
    if (!drag || !extent) return;
    const [lo, hi, l, r] = extent;
    const inv = (x) =>
      lo + (hi - lo) * Math.max(0, Math.min(1, (x - l) / (r - l)));
    const start = drag[0];
    drag = null;
    if (Math.abs(start - e.offsetX) > 12) {
      const range = [inv(start), inv(e.offsetX)].sort((a, b) => a - b);
      if (range[1] - range[0] > 1e-6) windowX = range;
      render();
    } else {
      render();
      tip(e.offsetX, e.offsetY);
    }
  };
  cv.onpointerleave = () => (hint.hidden = true);
  cv.onpointercancel = () => {
    drag = null;
    render();
  };
  cv.ondblclick = $("resetQ").onclick;
  new ResizeObserver(() => render()).observe(cv);
  $("imageQ").onclick = () => {
    if (!target) return;
    const id = target.source_id;
    if (cv.clientWidth > 660) {
      cv.toBlob((blob) => save(blob, "GaiaDR4_" + id + "_AL.png"));
      return;
    }
    const png = document.createElement("canvas");
    png.width = cv.width;
    png.height = cv.height + 130;
    const c = png.getContext("2d");
    c.fillStyle = "#0c1624";
    c.fillRect(0, 0, png.width, png.height);
    c.drawImage(cv, 0, 0);
    c.font = '22px "Noto Sans CJK SC",sans-serif';
    c.fillStyle = "#b3ccea";
    c.fillText(
      (agg ? "过境中位数" : "逐 CCD") +
        ($("usedQ").checked ? " · 仅 AGIS 采用" : ""),
      24,
      cv.height + 32,
    );
    if (!agg) {
      c.fillStyle = "#4ce1bc";
      c.fillText("● AGIS 采用", 24, cv.height + 77);
      if (!$("usedQ").checked) {
        c.fillStyle = "#ffb66b";
        c.fillText("● 未采用或未知", 215, cv.height + 77);
      }
    }
    png.toBlob((blob) => save(blob, "GaiaDR4_" + id + "_AL.png"));
  };
  function exampleOrbit(id) {
    if (busy) return;
    method(false);
    $("sid").value = id;
    loadTarget($("sid").value);
  }
  $("orbitSample").onclick = () => exampleOrbit("4655804854508423296");
  $("longSample").onclick = () => exampleOrbit("4656003281991828608");
  $("eccSample").onclick = () => exampleOrbit("4655675936766730624");
  $("weakSample").onclick = () => exampleOrbit("4656012937078289280");
  if (data) window.epochViewer.role(data.query);
})();
