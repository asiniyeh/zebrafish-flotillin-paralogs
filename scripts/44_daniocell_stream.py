"""Counts of the four flotillins and 14 marker genes in every cell of the Daniocell atlas (GSE223922). The 2.5 GB count matrix is
read as it downloads and is not stored; a dropped connection is resumed where it stopped. The cell, gene and metadata files are
fetched if 00_download.sh has not done so. Input for 45 and 46. Output: data/expr/daniocell/selected_counts.tsv.gz"""
import gzip, http.client, os, re, time, urllib.request, zlib
D = 'data/expr/daniocell'; os.makedirs(D, exist_ok=True)
U = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE223nnn/GSE223922/suppl/GSE223922_Sur2023_'
GENES = ['flot1a', 'flot1b', 'flot2a', 'flot2b', 'elavl3', 'snap25a', 'gap43', 'pcna', 'sox2', 'her4.1', 'gfap', 'slc17a6b', 'gad2', 'rbpms2b', 'isl2b', 'crx', 'vsx1', 'mbpa']
for f in ('counts_cols_cells.txt.gz', 'counts_rows_genes.txt.gz', 'metadata.tsv.gz'):
    if not os.path.exists(f'{D}/{f}'): urllib.request.urlretrieve(U + f, f'{D}/{f}')
genes = [l.strip().strip('"') for l in gzip.open(f'{D}/counts_rows_genes.txt.gz', 'rt')]; cells = [l.strip().strip('"') for l in gzip.open(f'{D}/counts_cols_cells.txt.gz', 'rt')]
row = {str(genes.index(g) + 1).encode(): g for g in GENES}; assert all(genes.count(g) == 1 for g in GENES)
size = int(urllib.request.urlopen(urllib.request.Request(U + 'counts.mtx.gz', method='HEAD'), timeout=60).headers['Content-Length'])
pat = re.compile(rb'\n(' + b'|'.join(row) + rb') (\d+) (\d+)'); Z = zlib.decompressobj(31); pos, tail, n, dims, lines, fails, t0, mark = 0, b'\n', 0, None, 0, 0, time.time(), 0
with gzip.open(f'{D}/selected_counts.part', 'wt') as out:
    out.write('gene\tcell\tcount\n')
    while pos < size:
        try:
            r = urllib.request.urlopen(urllib.request.Request(U + 'counts.mtx.gz', headers={'Range': f'bytes={pos}-'}), timeout=60); assert r.status == 206
            while b := r.read(1 << 22):
                pos += len(b); t = tail + Z.decompress(b); k = t.rfind(b'\n'); t, tail = t[:k], t[k:]; lines += t.count(b'\n'); fails = 0
                if dims is None: dims = [int(x) for x in next(l for l in t.split(b'\n') if l and not l.startswith(b'%')).split()]; head = sum(l.startswith(b'%') for l in t[:5000].split(b'\n')) + 1; assert dims[:2] == [len(genes), len(cells)], dims
                for g, c, v in pat.findall(t): out.write(f'{row[g]}\t{cells[int(c) - 1]}\t{int(v)}\n'); n += 1
                if pos // 250_000_000 > mark - 1: mark = pos // 250_000_000 + 1; print(f'{pos / 1e9:.2f} of {size / 1e9:.2f} GB, {n} values, {time.time() - t0:.0f} s', flush=True)
        except (OSError, http.client.HTTPException) as e:
            fails += 1; print('connection lost:', e, flush=True); time.sleep(5)
            if fails > 20: raise
    t = tail + Z.flush()
    for g, c, v in pat.findall(t): out.write(f'{row[g]}\t{cells[int(c) - 1]}\t{int(v)}\n'); n += 1
lines += t.rstrip(b'\n').count(b'\n'); assert Z.eof and lines - head == dims[2], (Z.eof, lines, head, dims)          # every entry of the matrix was read
os.replace(f'{D}/selected_counts.part', f'{D}/selected_counts.tsv.gz'); print('all', dims[2], 'entries read;', n, 'kept')
