/* Same-origin expression queries; full coverage queried in bounded batches. */
(() => {
  const form = document.getElementById('expression-form');
  if (!form) return;
  const status = document.getElementById('expression-status');
  const button = document.getElementById('expression-submit');
  let feature, distribution;
  const resize = () => {
    const canvas = document.getElementById('expression-feature');
    if (canvas.clientWidth) canvas.style.height = `${Math.max(320,Math.min(460,canvas.clientWidth+100))}px`;
    if (feature) feature.resize(); if (distribution) distribution.resize();
  };
  window.addEventListener('resize', resize);
  if (window.jQuery) window.jQuery('a[data-toggle="tab"]').on('shown.bs.tab', resize);
  const quantile = (a, p) => {
    const x = (a.length - 1) * p, i = Math.floor(x), d = x-i;
    return a[i] + (a[Math.min(i+1,a.length-1)]-a[i])*d;
  };
  form.addEventListener('submit', async event => {
    event.preventDefault();
    if (button.disabled) return;
    if (typeof expressionCellsReady === 'undefined' || !expressionCellsReady ||
        typeof fullDataset === 'undefined' || !fullDataset || !fullDataset.cell_id?.length) {
      status.textContent = 'Wait for the cell dataset to finish loading.'; return;
    }
    const gene = document.getElementById('expression-gene').value.trim();
    if (!gene) return;
    // Capture the displayed cohort so concurrent sampling changes cannot mix cells.
    const cells = fullDataset.cell_id.slice(), xs = fullDataset.umap_1.slice(),
      ys = fullDataset.umap_2.slice(), groups = fullDataset.cell_type.slice();
    button.disabled = true;
    if (feature) feature.clear(); if (distribution) distribution.clear();
    try {
      const values = new Map();
      for (let start = 0; start < cells.length; start += 50000) {
        status.textContent = `Loading ${gene}: ${start.toLocaleString()} / ${cells.length.toLocaleString()} cells…`;
        const response = await fetch('/agencrna/api/expression/', {
          method: 'POST', headers: {'Content-Type':'application/json'},
          body: JSON.stringify({geneName:gene,cells:cells.slice(start,start+50000)})
        });
        if (!response.ok) { const error = await response.json(); throw new Error(error.error || `HTTP ${response.status}`); }
        const body = await response.text();
        for (const line of body.trim().split('\n')) {
          if (!line) continue;
          const row = JSON.parse(line);
          if (!Number.isFinite(row.value) || row.value < 0) throw new Error('Invalid expression response.');
          values.set(row.cell_id,row.value);
        }
      }
      if (values.size !== new Set(cells).size) throw new Error('Incomplete expression response; please retry.');
      const grouped = new Map(), points = [];
      let max = 0, positive = 0;
      cells.forEach((cell,i) => {
        const value = values.get(cell);
        if (value > 0) positive++;
        max = Math.max(max,value);
        points.push([Number(xs[i]),Number(ys[i]),value]);
        if (!grouped.has(groups[i])) grouped.set(groups[i],[]);
        grouped.get(groups[i]).push(value);
      });
      // Draw expressing cells last so zero points do not hide their signal.
      points.sort((a,b) => a[2]-b[2]);
      feature = feature || echarts.init(document.getElementById('expression-feature'));
      feature.setOption({title:{text:`${gene} · RNA expression`},tooltip:{trigger:'item',renderMode:'richText'},
        grid:{left:55,right:20,top:55,bottom:100},
        xAxis:{name:'UMAP 1',nameLocation:'middle',nameGap:28,type:'value'},
        yAxis:{name:'UMAP 2',nameLocation:'middle',nameGap:38,type:'value'},
        visualMap:{min:0,max:max || 1,dimension:2,orient:'horizontal',left:'center',bottom:5,itemWidth:12,itemHeight:140,calculable:true,inRange:{color:['#dddddd','#ffb5b5','#ad001a']}},
        series:[{type:'scatter',symbolSize:3,progressive:5000,data:points}]},true);
      const labels = [...grouped.keys()].sort();
      const boxes = labels.map(label => {
        const a = grouped.get(label).sort((x,y) => x-y);
        return [a[0],quantile(a,.25),quantile(a,.5),quantile(a,.75),a[a.length-1]];
      });
      distribution = distribution || echarts.init(document.getElementById('expression-distribution'));
      distribution.setOption({title:{text:`${gene} · distribution by cell type`,textStyle:{fontSize:14}},tooltip:{trigger:'item',renderMode:'richText'},
        grid:{left:70,right:20,top:60,bottom:160},xAxis:{type:'category',data:labels,axisLabel:{rotate:55,interval:0}},
        yAxis:{type:'value',name:'Log-normalized RNA',nameLocation:'middle',nameGap:45},
        dataZoom:[{type:'slider',bottom:5,start:0,end:window.innerWidth<600 ? 30 : 100}],
        series:[{type:'boxplot',data:boxes}]},true);
      status.textContent = `${gene}: ${cells.length.toLocaleString()} loaded cells; ${positive.toLocaleString()} expressing cells. Zeros included. Maximum: ${max.toFixed(4)}.`;
      resize();
    } catch (error) {
      status.textContent = error.message;
    } finally { button.disabled = false; }
  });
})();
