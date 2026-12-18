/* ============================================================
   ai4s-workflow · 交互可视化
   数据来自 data/data.js（由复现结果 CSV 生成），图表用 ECharts 重绘
   ============================================================ */
(function () {
  const D = window.REPRO_DATA || {};
  const isECharts = typeof echarts !== 'undefined';

  const COLORS = ['#1e5aa8', '#0f8b8d', '#d97706', '#7c3aed', '#dc2626', '#2563eb'];
  const TREAT = ['CK', 'NPK', 'B22.5', 'B45', 'B90'];
  const FRACS = ['>2 mm', '0.25-2 mm', '0.053-0.25 mm', '<0.053 mm'];
  const VERDICT_ZH = {
    supported: '已支持', partially_supported: '部分支持',
    inconclusive: '不确定', not_tested: '未检验'
  };

  function el(id) { return document.getElementById(id); }
  function fmtP(p) {
    if (p === null || p === undefined) return 'NA';
    return p < 0.0005 ? '<0.001' : p.toFixed(4);
  }

  /* ---------- 通用 ECharts 主题片段 ---------- */
  const baseGrid = { left: 62, right: 24, top: 40, bottom: 56, containLabel: true };
  const axisLine = { lineStyle: { color: '#cbd5e1' } };
  const splitLine = { lineStyle: { color: '#eef2f7' } };

  function setChart(id, option) {
    const node = el(id);
    if (!node) return null;
    if (!isECharts) {
      node.innerHTML = '<div style="padding:40px;text-align:center;color:#94a3b8">图表库未能加载（离线环境）。数据仍可在仓库 data/ 目录查看。</div>';
      return null;
    }
    const c = echarts.init(node, null, { renderer: 'canvas' });
    c.setOption(option);
    return c;
  }

  /* =========================================================
     图1 · PCoA 群落结构交互散点图
     ========================================================= */
  function initPcoa() {
    const segB = el('pcoa-domain');
    const segF = el('pcoa-frac');
    let domain = 'bacteria';
    let fracMode = 'all';

    function draw() {
      const pts = (D.pcoa && D.pcoa[domain]) || [];
      const pvar = (D.pcoaVar || []).filter(v => v.d === domain);
      const p1 = (pvar.find(v => v.a === 'PC1') || {}).p;
      const p2 = (pvar.find(v => v.a === 'PC2') || {}).p;

      const shown = pts.filter(p => fracMode === 'all' || p.f === fracMode);
      const byT = {};
      TREAT.forEach(t => {
        byT[t] = shown.filter(p => p.t === t).map(p => [p.x, p.y, p.s, p.f]);
      });

      const series = TREAT.map((t, i) => ({
        name: t, type: 'scatter', symbolSize: 9,
        itemStyle: { color: COLORS[i], opacity: .82 },
        emphasis: { scale: 1.5, itemStyle: { opacity: 1 } },
        data: byT[t]
      }));

      setChart('chart-pcoa', {
        color: COLORS,
        tooltip: {
          trigger: 'item',
          formatter: p => `<b>${p.data[2]}</b><br/>处理：${p.seriesName}<br/>粒级：${p.data[3]}<br/>PC1 ${p.data[0]} · PC2 ${p.data[1]}`
        },
        legend: { top: 4, data: TREAT, textStyle: { color: '#5b6675' } },
        grid: baseGrid,
        xAxis: {
          type: 'value', name: `PC1 (${p1}%)`, nameLocation: 'middle', nameGap: 30,
          axisLine, splitLine, nameTextStyle: { color: '#5b6675' }
        },
        yAxis: {
          type: 'value', name: `PC2 (${p2}%)`, nameLocation: 'middle', nameGap: 42,
          axisLine, splitLine, nameTextStyle: { color: '#5b6675' }
        },
        series
      });
    }

    if (segB) segB.addEventListener('click', e => {
      if (!e.target.dataset.v) return;
      domain = e.target.dataset.v;
      [...segB.children].forEach(b => b.classList.toggle('active', b === e.target));
      draw();
    });
    if (segF) segF.addEventListener('change', () => { fracMode = segF.value; draw(); });
    draw();
  }

  /* =========================================================
     图2 · Alpha 多样性森林图（生物炭合并 vs NPK）
     ========================================================= */
  function initForest() {
    const rows = (D.alphaContrasts || []).slice();
    // 固定展示顺序：细菌丰富度、细菌Shannon、真菌丰富度、真菌Shannon × 两个粒级
    const order = [
      ['bacteria', '>2 mm', 'observed_otus'], ['bacteria', '>2 mm', 'shannon'],
      ['bacteria', '0.25-2 mm', 'observed_otus'], ['bacteria', '0.25-2 mm', 'shannon'],
      ['fungi', '>2 mm', 'observed_otus'], ['fungi', '>2 mm', 'shannon'],
      ['fungi', '0.25-2 mm', 'observed_otus'], ['fungi', '0.25-2 mm', 'shannon']
    ];
    const metricZh = { observed_otus: 'Observed OTUs', shannon: 'Shannon' };
    const domainZh = { bacteria: '细菌', fungi: '真菌' };
    const labelOf = r => `${domainZh[r.domain]} · ${r.fraction} · ${metricZh[r.metric]}`;

    const sorted = order.map(key => rows.find(r =>
      r.domain === key[0] && r.fraction === key[1] && r.metric === key[2])).filter(Boolean);

    // 用误差条：ECharts custom series
    const cats = sorted.map(labelOf);
    const diffs = sorted.map(r => r.diff);
    const lows = sorted.map(r => r.lo);
    const highs = sorted.map(r => r.hi);
    const colors = sorted.map(r => r.p < 0.05 ? '#dc2626' : '#94a3b8');

    const errData = sorted.map((r, i) => [r.lo, r.hi]);

    setChart('chart-forest', {
      tooltip: {
        trigger: 'axis', axisPointer: { type: 'shadow' },
        formatter: params => {
          const i = params[0].dataIndex;
          const r = sorted[i];
          return `<b>${labelOf(r)}</b><br/>NPK 均值 ${r.npk} · 生物炭 ${r.biochar}<br/>` +
            `差值 ${r.diff} [${r.lo}, ${r.hi}]<br/>Welch p = ${fmtP(r.p)} · d = ${r.d}`;
        }
      },
      grid: { left: 190, right: 40, top: 30, bottom: 50, containLabel: true },
      xAxis: { type: 'value', name: '生物炭 − NPK（差值）', nameLocation: 'middle', nameGap: 30,
        axisLine, splitLine, nameTextStyle: { color: '#5b6675' } },
      yAxis: {
        type: 'category', data: cats, inverse: true,
        axisTick: { show: false }, axisLine: { show: false },
        axisLabel: { color: '#334155', fontSize: 11 }
      },
      series: [
        {
          name: '误差条', type: 'custom', silent: true,
          renderItem: (params, api) => {
            const i = params.dataIndex;
            const y = api.coord([0, i])[1];
            const xLo = api.coord([lows[i], 0])[0];
            const xHi = api.coord([highs[i], 0])[0];
            const xMid = api.coord([diffs[i], 0])[0];
            const h = 6;
            return {
              type: 'group', children: [
                { type: 'line', shape: { x1: xLo, y1: y, x2: xHi, y2: y },
                  style: { stroke: colors[i], lineWidth: 2 } },
                { type: 'line', shape: { x1: xLo, y1: y - h, x2: xLo, y2: y + h },
                  style: { stroke: colors[i], lineWidth: 2 } },
                { type: 'line', shape: { x1: xHi, y1: y - h, x2: xHi, y2: y + h },
                  style: { stroke: colors[i], lineWidth: 2 } },
                { type: 'circle', shape: { cx: xMid, cy: y, r: 6 },
                  style: { fill: colors[i] } }
              ]
            };
          },
          data: errData
        },
        {
          name: '零线', type: 'line', silent: true, symbol: 'none',
          data: [], markLine: {
            silent: true, symbol: 'none',
            lineStyle: { color: '#64748b', type: 'dashed', width: 1 },
            data: [{ xAxis: 0 }]
          }
        }
      ]
    });
  }

  /* =========================================================
     图3 · 各处理 Alpha 多样性分组柱状图
     ========================================================= */
  function initAlphaBar() {
    const selD = el('alpha-domain');
    const selM = el('alpha-metric');
    let domain = 'bacteria', metric = 'observed_otus';

    function draw() {
      const all = (D.alphaGroups || []).filter(r => r.domain === domain && r.metric === metric);
      const fracs = ['>2 mm', '0.25-2 mm'];
      const series = TREAT.map((t, i) => ({
        name: t, type: 'bar',
        emphasis: { focus: 'series' },
        data: fracs.map(f => {
          const r = all.find(x => x.t === t && x.fraction === f);
          return r ? r.mean : null;
        })
      }));
      setChart('chart-alpha', {
        color: COLORS,
        tooltip: { trigger: 'axis', axisPointer: { type: 'shadow' } },
        legend: { top: 4, data: TREAT, textStyle: { color: '#5b6675' } },
        grid: baseGrid,
        xAxis: { type: 'category', data: fracs, axisLine, axisTick: { show: false },
          axisLabel: { color: '#334155', fontWeight: 600 } },
        yAxis: { type: 'value', name: metric === 'shannon' ? 'Shannon' : 'Observed OTUs',
          axisLine, splitLine, nameTextStyle: { color: '#5b6675' } },
        series
      });
    }
    if (selD) selD.addEventListener('change', () => { domain = selD.value; draw(); });
    if (selM) selM.addEventListener('change', () => { metric = selM.value; draw(); });
    draw();
  }

  /* =========================================================
     图4 · 重点门相对丰度柱状图
     ========================================================= */
  function initPhylum() {
    const segD = el('phylum-domain');
    const segP = el('phylum-name');
    let domain = 'bacteria', phylum = null;

    function phylaList() {
      const s = [...new Set((D.phylum || []).filter(r => r.domain === domain).map(r => r.phylum))];
      return s;
    }
    function ensurePhylum() {
      const list = phylaList();
      if (!list.includes(phylum)) phylum = list[0];
      if (segP) {
        segP.innerHTML = list.map(p => `<button data-v="${p}" class="${p === phylum ? 'active' : ''}">${p}</button>`).join('');
      }
    }
    function draw() {
      ensurePhylum();
      const rows = (D.phylum || []).filter(r => r.domain === domain && r.phylum === phylum);
      const data = TREAT.map(t => {
        const r = rows.find(x => x.t === t);
        return r ? r.mean : null;
      });
      const sds = TREAT.map(t => {
        const r = rows.find(x => x.t === t);
        return r ? r.sd : 0;
      });
      setChart('chart-phylum', {
        tooltip: { trigger: 'axis', axisPointer: { type: 'shadow' },
          formatter: p => {
            const i = p[0].dataIndex;
            return `<b>${TREAT[i]}</b><br/>${phylum} 均值 ${data[i]}%<br/>SD ${sds[i]}`;
          } },
        grid: baseGrid,
        xAxis: { type: 'category', data: TREAT, axisLine, axisTick: { show: false },
          axisLabel: { color: '#334155', fontWeight: 600 } },
        yAxis: { type: 'value', name: '相对丰度 (%)', axisLine, splitLine,
          nameTextStyle: { color: '#5b6675' } },
        series: [{
          type: 'bar', barMaxWidth: 56,
          data: data.map((v, i) => ({
            value: v,
            itemStyle: { color: TREAT[i].startsWith('B') ? '#0f8b8d' : '#94a3b8', borderRadius: [5, 5, 0, 0] }
          })),
          markLine: {
            silent: true, symbol: 'none',
            lineStyle: { color: '#c0392b', type: 'dashed' },
            label: { formatter: 'NPK 均值', color: '#c0392b', fontSize: 11 },
            data: [{ yAxis: data[1] }]
          }
        }]
      });
    }
    if (segD) segD.addEventListener('click', e => {
      if (!e.target.dataset.v) return;
      domain = e.target.dataset.v; phylum = null;
      [...segD.children].forEach(b => b.classList.toggle('active', b === e.target));
      draw();
    });
    if (segP) segP.addEventListener('click', e => {
      if (!e.target.dataset.v) return;
      phylum = e.target.dataset.v;
      [...segP.children].forEach(b => b.classList.toggle('active', b === e.target));
      draw();
    });
    draw();
  }

  /* =========================================================
     图5 · PERMANOVA R² + 离散度 p 值
     ========================================================= */
  function initPermanova() {
    const rows = (D.permanova || []);
    const terms = ['treatment', 'fraction', 'treatment x fraction'];
    const termZh = { treatment: '处理', fraction: '团聚体粒级', 'treatment x fraction': '交互' };
    const datasets = ['bacteria', 'fungi'];
    const series = datasets.map((d, i) => ({
      name: d === 'bacteria' ? '细菌' : '真菌', type: 'bar',
      data: terms.map(t => {
        const r = rows.find(x => x.d === d && x.term === t);
        return r ? r.R2 : null;
      }),
      itemStyle: { borderRadius: [4, 4, 0, 0] }
    }));
    setChart('chart-permanova', {
      color: ['#1e5aa8', '#0f8b8d'],
      tooltip: { trigger: 'axis', axisPointer: { type: 'shadow' },
        formatter: p => {
          let s = `<b>${p[0].axisValue}</b>`;
          p.forEach(x => {
            const d = x.seriesName === '细菌' ? 'bacteria' : 'fungi';
            const r = rows.find(y => y.d === d && y.term === terms[x.dataIndex]);
            s += `<br/>${x.marker}${x.seriesName} R²=${x.value} · F=${r ? r.F : 'NA'} · p=${r ? fmtP(r.p) : 'NA'}`;
          });
          return s;
        } },
      legend: { top: 4, data: ['细菌', '真菌'], textStyle: { color: '#5b6675' } },
      grid: baseGrid,
      xAxis: { type: 'category', data: terms.map(t => termZh[t]), axisLine, axisTick: { show: false },
        axisLabel: { color: '#334155', fontWeight: 600 } },
      yAxis: { type: 'value', name: 'R² (解释度)', axisLine, splitLine, nameTextStyle: { color: '#5b6675' } },
      series
    });

    // 离散度
    const disp = (D.dispersion || []).filter(r => r.fraction !== 'all');
    const fracs = ['>2 mm', '0.25-2 mm', '0.053-0.25 mm', '<0.053 mm'];
    const dSeries = datasets.map((d, i) => ({
      name: d === 'bacteria' ? '细菌' : '真菌', type: 'bar',
      data: fracs.map(f => {
        const r = disp.find(x => x.d === d && x.fraction === f);
        return r ? r.p : null;
      }),
      itemStyle: { borderRadius: [4, 4, 0, 0] }
    }));
    setChart('chart-dispersion', {
      color: ['#1e5aa8', '#0f8b8d'],
      tooltip: { trigger: 'axis', axisPointer: { type: 'shadow' },
        valueFormatter: v => 'p = ' + fmtP(v) },
      legend: { top: 4, data: ['细菌', '真菌'], textStyle: { color: '#5b6675' } },
      grid: baseGrid,
      xAxis: { type: 'category', data: fracs, axisLine, axisTick: { show: false },
        axisLabel: { color: '#334155', fontSize: 10 } },
      yAxis: { type: 'value', name: '离散度置换检验 p', max: 0.1, axisLine, splitLine,
        nameTextStyle: { color: '#5b6675' } },
      series: dSeries.concat([{
        name: 'α=0.05', type: 'line', symbol: 'none', silent: true,
        data: fracs.map(() => 0.05),
        lineStyle: { color: '#c0392b', type: 'dashed', width: 1.5 }
      }])
    });
  }

  /* =========================================================
     结论矩阵表格
     ========================================================= */
  function renderMatrix() {
    const tbody = el('matrix-body');
    if (!tbody) return;
    const rows = D.conclusion || [];
    tbody.innerHTML = rows.map(r => `
      <tr>
        <td><span class="pid">${r.id}</span></td>
        <td>${r.h}</td>
        <td><span class="pill ${r.verdict}">${VERDICT_ZH[r.verdict] || r.verdict}</span></td>
        <td><div class="claim">${r.claim}</div><div class="limit">局限：${r.limit}</div></td>
      </tr>
    `).join('');
  }

  /* ---------- 导航高亮 ---------- */
  function initScrollSpy() {
    const links = [...document.querySelectorAll('nav.toc a')];
    const secs = links.map(a => el(a.getAttribute('href').slice(1))).filter(Boolean);
    if (!('IntersectionObserver' in window) || !secs.length) return;
    const obs = new IntersectionObserver(entries => {
      entries.forEach(e => {
        if (e.isIntersecting) {
          links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === '#' + e.target.id));
        }
      });
    }, { rootMargin: '-20% 0px -70% 0px' });
    secs.forEach(s => obs.observe(s));
  }

  /* ---------- 启动 ---------- */
  function boot() {
    initPcoa();
    initForest();
    initAlphaBar();
    initPhylum();
    initPermanova();
    renderMatrix();
    initScrollSpy();
    window.addEventListener('resize', () => {
      document.querySelectorAll('.chart canvas').forEach(c => {
        const inst = echarts.getInstanceByDom(c.parentElement);
        if (inst) inst.resize();
      });
    });
  }
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', boot);
  } else {
    boot();
  }
})();
