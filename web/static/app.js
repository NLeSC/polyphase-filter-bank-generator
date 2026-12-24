import { getFilter, getChannelized } from "./api.js";
import { LineChart } from "./chart.js";

const MAX_COEFFICIENTS = 16384; // the same limit as in server.cc
const COLORS = { Hamming: "var(--series-1)", Blackman: "var(--series-2)", Gaussian: "var(--series-3)", Kaiser: "var(--series-4)",
                 "Plain FFT": "var(--series-5)" };

const $ = id => document.getElementById(id);
const channelsInput = $("channels"), tapsInput = $("taps");
const frequencyInput = $("frequency"), fftInput = $("fft");
const windowInputs = [...document.querySelectorAll("input[name=window]")];
const dB = value => `${value.toFixed(1)} dB`;
// Below -140 dB it is only rounding noise. Adding 0 turns -0 into 0.
const power = value => value < -140 ? "below -140 dB" : dB(Math.round(value * 10) / 10 + 0);

const responseChart = new LineChart($("response"), {
  label: "Frequency response of the prototype filter. Use the arrow keys to read values, plus and minus to zoom, and 0 to reset the zoom.",
  xTitle: "Distance from the channel centre (channel widths)", yTitle: "Gain (dB)",
  formatX: x => `${x.toFixed(3)} channel widths`, formatTick: String,
  formatY: (y, span) => `${y.toFixed(span < 1 ? 4 : span < 20 ? 2 : 1)} dB`,
  zoom: true, minYSpan: 0.01, onZoom: zoomed => { $("reset-zoom").disabled = !zoomed; },
});
const coefficientChart = new LineChart($("coefficients"), {
  label: "Coefficients of the prototype filter. Use the arrow keys to read values.",
  xTitle: "Coefficient number", yTitle: "Coefficient",
  formatX: x => `n = ${x}`, formatY: y => y.toPrecision(4), formatTick: String,
});

const channelChart = new LineChart($("channelized"), {
  label: "Power in each channel. Use the arrow keys to read values, and the slider above to move the signal.",
  xTitle: "Frequency", yTitle: "Power (dB)",
  formatX: (x, k) => `channel ${k % channelized.channels}`, formatY: power, formatTick: String,
  x2Title: "Channel", step: true, onDrag: x => { frequencyInput.value = x; moveSignal(); },
});

let filter = null, channelized = null; // the last replies of the server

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

function drawChannels() {
  if (!channelized) return;
  const { channels, frequency, banks } = channelized;
  const chosen = new Set(windowInputs.filter(input => input.checked).map(input => input.value));
  if (fftInput.checked) chosen.add("Plain FFT");
  const shown = banks.filter(bank => chosen.has(bank.name));

  // Channel 0 is centred at -0.5, which is the same frequency as 0.5: one half
  // of it is at each end of the band. So it is drawn twice.
  const around = [...banks[0].power.keys(), 0];
  // Number every channel, or if there are too many every 2nd, 4th, and so on.
  let labelStep = 1;
  while (channels / labelStep > (channels > 100 ? 16 : 32)) labelStep *= 2;
  channelChart.draw({
    x: around.map((_, i) => i / channels - 0.5), yRange: [-140, 10],
    series: shown.map(bank => ({ name: bank.name, color: COLORS[bank.name], y: around.map(k => bank.power[k]) })),
    markers: [{ x: frequency, label: "signal" }],
    x2Labels: around.map((k, i) => ({ x: i / channels - 0.5, label: k })).filter((_, i) => i % labelStep === 0),
  });

  const position = (frequency + 0.5) * channels, nearest = Math.round(position), offset = position - nearest;
  const wrap = k => (k + channels) % channels, own = wrap(nearest);
  const next = wrap(nearest + (offset < 0 ? -1 : 1)), other = wrap(nearest + (offset < 0 ? 1 : -1));
  $("signal-channel").textContent = `Channel ${own}, ${Math.abs(offset).toFixed(2)} channel widths from its centre`;
  fillTable($("channel-summary"), ["", "In its own channel", "In the nearest other channel", "Worst of the rest"],
    banks.map(bank => [bank.name, power(bank.power[own]), power(bank.power[next]),
      power(bank.power.reduce((worst, p, k) => [own, next, other].includes(k) ? worst : Math.max(worst, p), -Infinity))]));
  fillTable($("channel-table"), ["Channel", ...shown.map(bank => bank.name)],
    banks[0].power.map((_, k) => [k, ...shown.map(bank => power(bank.power[k]))]));
}

function drawAll() {
  draw();
  drawChannels();
}

// Makes a function that runs the task, one at a time. If it is called while the
// task runs, the task runs once more after that, with the latest settings.
function latest(task) {
  let busy = false, changed = false;
  return async () => {
    changed = true;
    if (busy) return;
    busy = true;
    while (changed) {
      changed = false;
      let message = "";
      try {
        await task();
      } catch (error) {
        message = `Cannot get the data (${error.message.trim()}). Is the server still running?`;
      }
      $("error").textContent = message;
      $("error").hidden = !message;
      document.body.classList.toggle("stale", message !== "");
    }
    busy = false;
  };
}

const updateFilter = latest(async () => {
  filter = await getFilter(channelsInput.value, tapsInput.value);
  draw();
});

const updateChannels = latest(async () => {
  channelized = await getChannelized(channelsInput.value, tapsInput.value, frequencyInput.value);
  drawChannels();
});

function update() {
  const channels = +channelsInput.value;
  tapsInput.max = Math.min(64, MAX_COEFFICIENTS / channels); // lowers the value too, if needed
  $("taps-value").textContent = tapsInput.value;
  $("size").textContent = `${(channels * tapsInput.value).toLocaleString("en")} coefficients`;
  updateFilter();
  updateChannels();
}

function moveSignal() {
  $("frequency-value").textContent = (+frequencyInput.value).toFixed(3);
  updateChannels();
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
for (const input of windowInputs) input.addEventListener("input", drawAll);
fftInput.addEventListener("input", drawChannels);
frequencyInput.addEventListener("input", moveSignal);
$("reset-zoom").addEventListener("click", () => responseChart.resetZoom());
$("download").addEventListener("click", download);
moveSignal();
update();
