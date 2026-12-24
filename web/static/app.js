import { getFilter } from "./api.js";
import { LineChart } from "./chart.js";

const MAX_COEFFICIENTS = 16384; // the same limit as in server.cc
const COLORS = { Hamming: "var(--series-1)", Blackman: "var(--series-2)", Gaussian: "var(--series-3)", Kaiser: "var(--series-4)" };

const $ = id => document.getElementById(id);
const channelsInput = $("channels"), tapsInput = $("taps");
const windowInputs = [...document.querySelectorAll("input[name=window]")];
const dB = value => `${value.toFixed(1)} dB`;

const responseChart = new LineChart($("response"), {
  label: "Frequency response of the prototype filter. Use the arrow keys to read values, plus and minus to zoom, and 0 to reset the zoom.",
  xTitle: "Distance from the channel centre (channel widths)", yTitle: "Gain (dB)",
  formatX: x => `${x.toFixed(3)} channel widths`, formatTick: String,
  formatY: (y, span) => `${y.toFixed(span < 1 ? 4 : span < 20 ? 2 : 1)} dB`,
  zoom: true, minYSpan: 0.01, onZoom: zoomed => { $("reset-zoom").disabled = !zoomed; },
});
const coefficientChart = new LineChart($("coefficients"), {
  label: "Coefficients of the prototype filter. Use the arrow keys to read values.",
  xTitle: "Coefficient number (n)", yTitle: "Coefficient",
  formatX: x => `n = ${x}`, formatY: y => y.toPrecision(4), formatTick: String,
});

let filter = null; // the last reply of the server

function fillTable(table, head, rows) {
  const line = (cells, tag) => {
    const tr = document.createElement("tr");
    for (const text of cells) {
      const cell = document.createElement(tag);
      cell.textContent = text;
      tr.append(cell);
    }
    return tr;
  };
  table.replaceChildren(line(head, "th"), ...rows.map(row => line(row, "td")));
}

function draw() {
  if (!filter) return;
  const { channels, pointsPerChannel } = filter;
  const chosen = new Set(windowInputs.filter(input => input.checked).map(input => input.value));
  const windows = filter.windows.filter(w => chosen.has(w.name));

  const x = filter.windows[0].response.map((_, i) => i / pointsPerChannel);
  responseChart.draw({
    x, yRange: [-140, 10],
    series: windows.map(w => ({ name: w.name, color: COLORS[w.name], y: w.response })),
    markers: [{ x: 0.5, label: "channel edge" }, { x: 1, label: "next channel centre" }],
  });

  // The filter is smooth, so for the plot some 2000 points are plenty.
  const length = filter.windows[0].coefficients.length, stride = Math.ceil(length / 2000);
  const positions = [];
  for (let n = 0; n < length; n += stride) positions.push(n);
  const all = filter.windows.flatMap(w => w.coefficients); // all windows, so the axis stays put
  const min = all.reduce((a, b) => Math.min(a, b)), max = all.reduce((a, b) => Math.max(a, b));
  coefficientChart.draw({
    x: positions, yRange: [min * 1.1, max * 1.05],
    series: windows.map(w => ({ name: w.name, color: COLORS[w.name], y: positions.map(n => w.coefficients[n]) })),
  });

  fillTable($("summary"), ["Window", "At the channel edge", "At the next channel centre", "Worst case beyond that"],
    filter.windows.map(w => [w.name, dB(w.edge), dB(w.nextCentre), dB(w.worstBeyond)]));

  const names = windows.map(w => w.name);
  const eighth = pointsPerChannel / 8;
  fillTable($("response-table"), ["Channel widths", ...names],
    x.flatMap((v, i) => i % eighth ? [] : [[v.toFixed(3), ...windows.map(w => dB(w.response[i]))]]));
  const step = Math.max(1, Math.floor(length / 64));
  fillTable($("coefficient-table"), ["n", ...names],
    Array.from({ length: Math.ceil(length / step) }, (_, i) => [i * step, ...windows.map(w => w.coefficients[i * step].toPrecision(6))]));
}

// Only one request at a time; while it runs, remember that the settings changed.
let busy = false, changed = false;

async function update() {
  const channels = +channelsInput.value;
  tapsInput.max = Math.min(64, MAX_COEFFICIENTS / channels); // lowers the value too, if needed
  $("taps-value").textContent = tapsInput.value;
  $("size").textContent = `${(channels * tapsInput.value).toLocaleString("en")} coefficients`;

  changed = true;
  if (busy) return;
  busy = true;
  while (changed) {
    changed = false;
    try {
      filter = await getFilter(channelsInput.value, tapsInput.value);
      $("error").hidden = true;
      draw();
    } catch (error) {
      $("error").textContent = `Cannot get the filter (${error.message.trim()}). Is the server still running?`;
      $("error").hidden = false;
    }
    document.body.classList.toggle("stale", !$("error").hidden);
  }
  busy = false;
}

function download() {
  if (!filter) return;
  const lines = [["n", ...filter.windows.map(w => w.name)].join(",")];
  filter.windows[0].coefficients.forEach((_, n) => lines.push([n, ...filter.windows.map(w => w.coefficients[n])].join(",")));
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([lines.join("\n") + "\n"], { type: "text/csv" }));
  link.download = `filter-${filter.channels}x${filter.taps}.csv`;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}

channelsInput.addEventListener("input", update);
tapsInput.addEventListener("input", update);
for (const input of windowInputs) input.addEventListener("input", draw);
$("reset-zoom").addEventListener("click", () => responseChart.resetZoom());
$("download").addEventListener("click", download);
update();
