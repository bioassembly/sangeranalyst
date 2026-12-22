// Minimal ZIP writer for the batch download. Entries are stored, not compressed,
// with UTF-8 names. Kept DOM-free so Node's built-in test runner can verify it.
const CRC_TABLE = Uint32Array.from({ length: 256 }, (_, value) => {
  for (let bit = 0; bit < 8; bit++) value = value & 1 ? 0xEDB88320 ^ (value >>> 1) : value >>> 1;
  return value;
});

export function crc32(bytes) {
  let crc = -1;
  for (let i = 0; i < bytes.length; i++) crc = CRC_TABLE[(crc ^ bytes[i]) & 0xFF] ^ (crc >>> 8);
  return (crc ^ -1) >>> 0;
}

export function createZip(files, modified = new Date()) {
  const encoder = new TextEncoder();
  const time = (modified.getHours() << 11) | (modified.getMinutes() << 5) | (modified.getSeconds() >> 1);
  const date = ((modified.getFullYear() - 1980) << 9) | ((modified.getMonth() + 1) << 5) | modified.getDate();
  const paths = new Set();
  let offset = 0, directorySize = 0;

  const entries = files.map(({ path, data }) => {
    // Some file systems ignore case, so names that differ only by case would collide.
    const unique = path.toLowerCase();
    if (!path || /^\/|\\|(?:^|\/)\.{0,2}(?:\/|$)/.test(path) || paths.has(unique)) throw new Error(`Invalid ZIP entry: ${path}`);
    paths.add(unique);
    const name = encoder.encode(path);
    const bytes = typeof data === 'string' ? encoder.encode(data) : data;
    const entry = { name, bytes, crc: crc32(bytes), offset };
    offset += 30 + name.length + bytes.length;
    directorySize += 46 + name.length;
    return entry;
  });
  // Larger archives need ZIP64 records, which this writer does not produce.
  if (entries.length > 0xFFFF || offset + directorySize > 0xFFFFFFFF) throw new Error('These results are too large for one ZIP file.');

  const zip = new Uint8Array(offset + directorySize + 22);
  const view = new DataView(zip.buffer);
  let position = 0;
  const put16 = value => { view.setUint16(position, value, true); position += 2; };
  const put32 = value => { view.setUint32(position, value, true); position += 4; };
  const putBytes = bytes => { zip.set(bytes, position); position += bytes.length; };
  const putDetails = ({ name, bytes, crc }) => {
    put16(20); // ZIP version needed to extract
    put16(0x0800); // UTF-8 file names
    put16(0); // stored without compression
    put16(time);
    put16(date);
    put32(crc);
    put32(bytes.length);
    put32(bytes.length);
    put16(name.length);
    put16(0); // no extra field
  };

  for (const entry of entries) {
    put32(0x04034B50);
    putDetails(entry);
    putBytes(entry.name);
    putBytes(entry.bytes);
  }
  for (const entry of entries) {
    put32(0x02014B50);
    put16(20); // made by ZIP version 2.0
    putDetails(entry);
    put16(0); // no comment
    put16(0); // first disk
    put16(0); // no internal attributes
    put32(0); // no external attributes
    put32(entry.offset);
    putBytes(entry.name);
  }
  put32(0x06054B50);
  put16(0);
  put16(0);
  put16(entries.length);
  put16(entries.length);
  put32(directorySize);
  put32(offset);
  put16(0);
  return zip;
}
