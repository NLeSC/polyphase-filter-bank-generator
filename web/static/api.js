// All computation goes through this module. To run the demo without a server,
// replace it by one that calls the library compiled to WebAssembly.

async function get(url) {
  const reply = await fetch(url);
  if (!reply.ok) throw new Error(await reply.text());
  return reply.json();
}

export function getFilter(channels, taps) {
  return get(`api/filter?channels=${channels}&taps=${taps}`);
}

export function getChannelized(channels, taps, frequency) {
  return get(`api/channelize?channels=${channels}&taps=${taps}&frequency=${frequency}`);
}

export function getReconstructed(channels, taps, frequency, windows) {
  return get(`api/reconstruct?channels=${channels}&taps=${taps}&frequency=${frequency}&windows=${windows.join(",")}`);
}
