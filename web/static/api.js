// All computation goes through this module. To run the demo without a server,
// replace it by one that calls the library compiled to WebAssembly.

export async function getFilter(channels, taps) {
  const reply = await fetch(`api/filter?channels=${channels}&taps=${taps}`);
  if (!reply.ok) throw new Error(await reply.text());
  return reply.json();
}
