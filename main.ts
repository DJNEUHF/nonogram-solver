import { readdirSync, readFileSync, writeFileSync, mkdirSync, statSync } from "node:fs";
import { join } from "node:path";

const UNK = 0;
const FIL = 1;
const EMP = 2;

const STRIDE = 256;
const MAXK = 128;
const CAP = 1e15;

const GLOBAL_NODES = 30000;
const GLOBAL_ANALYZE = 600000;

const ggA = new Float64Array((MAXK + 2) * STRIDE);
const ggB = new Float64Array((MAXK + 2) * STRIDE);
const preEmpA = new Int32Array(STRIDE + 2);
const preFilA = new Int32Array(STRIDE + 2);
const preEmpB = new Int32Array(STRIDE + 2);
const preFilB = new Int32Array(STRIDE + 2);
const revCells = new Uint8Array(STRIDE + 2);
const diffBuf = new Int32Array(STRIDE + 4);
const covBuf = new Uint8Array(STRIDE + 2);
const resBuf = new Uint8Array(STRIDE + 2);
const colBuf = new Uint8Array(STRIDE + 2);

const rowCnt = new Float64Array(STRIDE + 2);
const colCnt = new Float64Array(STRIDE + 2);
const rowUnk = new Int32Array(STRIDE + 2);
const colUnk = new Int32Array(STRIDE + 2);
const rowIn = new Uint8Array(STRIDE + 2);
const colIn = new Uint8Array(STRIDE + 2);
const rq: number[] = [];
const cq: number[] = [];

type Puzzle = {
  w: number;
  h: number;
  rowClues: number[][];
  rowRev: number[][];
  colClues: number[][];
  colRev: number[][];
};

type Budget = { nodes: number; analyze: number };

function buildGG(
  blocks: number[],
  cells: Uint8Array,
  n: number,
  out: Float64Array,
  pe: Int32Array,
  pf: Int32Array
): void {
  const k = blocks.length;
  pe[0] = 0;
  pf[0] = 0;
  for (let x = 0; x < n; x++) {
    pe[x + 1] = pe[x] + (cells[x] === EMP ? 1 : 0);
    pf[x + 1] = pf[x] + (cells[x] === FIL ? 1 : 0);
  }
  let okE = 1;
  out[0] = 1;
  for (let x = 1; x <= n; x++) {
    if (cells[x - 1] === FIL) okE = 0;
    out[x] = okE;
  }
  for (let i = 0; i < k; i++) {
    const b = blocks[i];
    const base = (i + 1) * STRIDE;
    const prev = i * STRIDE;
    let g = 0;
    for (let x = 0; x <= n; x++) {
      let add = 0;
      const s = x - b;
      if (s >= 0 && pe[s + b] === pe[s]) {
        if (i === 0) {
          if (pf[s] === 0) add = 1;
        } else if (s >= 1) {
          add = out[prev + s - 1];
        }
      }
      let cur = add;
      if (x >= 1 && cells[x - 1] !== FIL) cur += g;
      if (cur > CAP) cur = CAP;
      out[base + x] = cur;
      g = cur;
    }
  }
}

// Returns capped number of placements consistent with `cells`, or -1 on
// contradiction. Fills res[c]: bit0 = cell can be empty, bit1 = can be filled.
function analyze(
  blocks: number[],
  rblocks: number[],
  cells: Uint8Array,
  n: number,
  res: Uint8Array
): number {
  const k = blocks.length;
  buildGG(blocks, cells, n, ggA, preEmpA, preFilA);
  if (k === 0) {
    if (ggA[n] === 0) return -1;
    for (let c = 0; c < n; c++) res[c] = 1;
    return 1;
  }
  const total = ggA[k * STRIDE + n];
  if (total === 0) return -1;
  for (let c = 0; c < n; c++) revCells[c] = cells[n - 1 - c];
  buildGG(rblocks, revCells, n, ggB, preEmpB, preFilB);

  diffBuf.fill(0, 0, n + 2);
  for (let i = 0; i < k; i++) {
    const b = blocks[i];
    const prev = i * STRIDE;
    const pm = (k - 1 - i) * STRIDE;
    for (let s = 0; s + b <= n; s++) {
      if (preEmpA[s + b] !== preEmpA[s]) continue;
      let pre = false;
      if (i === 0) pre = ggA[s] !== 0;
      else pre = s >= 1 && ggA[prev + s - 1] !== 0;
      if (!pre) continue;
      const e = s + b;
      let post = false;
      if (e === n) post = i === k - 1;
      else post = cells[e] !== FIL && ggB[pm + (n - 1 - e)] !== 0;
      if (!post) continue;
      diffBuf[s]++;
      diffBuf[e]--;
    }
  }
  let acc = 0;
  for (let c = 0; c < n; c++) {
    acc += diffBuf[c];
    covBuf[c] = acc > 0 ? 1 : 0;
  }

  for (let c = 0; c < n; c++) {
    let canE = 0;
    if (cells[c] !== FIL) {
      const xm = n - 1 - c;
      for (let i = 0; i <= k; i++) {
        if (ggA[i * STRIDE + c] !== 0 && ggB[(k - i) * STRIDE + xm] !== 0) {
          canE = 1;
          break;
        }
      }
    }
    const canF = covBuf[c];
    if (canE === 0 && canF === 0) return -1;
    res[c] = canE | (canF << 1);
  }
  return total;
}

function propagate(p: Puzzle, g: Uint8Array, bud: Budget): boolean {
  const w = p.w;
  const h = p.h;
  rq.length = 0;
  cq.length = 0;
  for (let r = 0; r < h; r++) {
    rowIn[r] = 1;
    rq.push(r);
  }
  for (let c = 0; c < w; c++) {
    colIn[c] = 1;
    cq.push(c);
  }
  while (rq.length > 0 || cq.length > 0) {
    while (rq.length > 0) {
      const r = rq.pop() as number;
      rowIn[r] = 0;
      bud.analyze--;
      if (bud.analyze < 0) return false;
      const off = r * w;
      const cnt = analyze(p.rowClues[r], p.rowRev[r], g.subarray(off, off + w), w, resBuf);
      if (cnt < 0) return false;
      rowCnt[r] = cnt;
      let u = 0;
      for (let c = 0; c < w; c++) {
        const v = resBuf[c];
        const nv = v === 3 ? UNK : v === 1 ? EMP : FIL;
        if (g[off + c] !== nv) {
          g[off + c] = nv;
          if (colIn[c] === 0) {
            colIn[c] = 1;
            cq.push(c);
          }
        }
        if (nv === UNK) u++;
      }
      rowUnk[r] = u;
    }
    while (cq.length > 0) {
      const c = cq.pop() as number;
      colIn[c] = 0;
      bud.analyze--;
      if (bud.analyze < 0) return false;
      for (let r = 0; r < h; r++) colBuf[r] = g[r * w + c];
      const cnt = analyze(p.colClues[c], p.colRev[c], colBuf.subarray(0, h), h, resBuf);
      if (cnt < 0) return false;
      colCnt[c] = cnt;
      let u = 0;
      for (let r = 0; r < h; r++) {
        const v = resBuf[r];
        const nv = v === 3 ? UNK : v === 1 ? EMP : FIL;
        if (g[r * w + c] !== nv) {
          g[r * w + c] = nv;
          if (rowIn[r] === 0) {
            rowIn[r] = 1;
            rq.push(r);
          }
        }
        if (nv === UNK) u++;
      }
      colUnk[c] = u;
    }
  }
  return true;
}

function chooseCell(p: Puzzle, g: Uint8Array): number {
  const w = p.w;
  const h = p.h;
  let best = -1;
  let bestScore = Infinity;
  let bestTie = Infinity;
  for (let r = 0; r < h; r++) {
    if (rowUnk[r] === 0) continue;
    const rc = rowCnt[r];
    const ru = rowUnk[r];
    const off = r * w;
    for (let c = 0; c < w; c++) {
      if (g[off + c] !== UNK) continue;
      const cc = colCnt[c];
      const cu = colUnk[c];
      const score = rc < cc ? rc : cc;
      const tie = ru < cu ? ru : cu;
      if (score < bestScore || (score === bestScore && tie < bestTie)) {
        bestScore = score;
        bestTie = tie;
        best = off + c;
      }
    }
  }
  return best;
}

function search(p: Puzzle, g: Uint8Array, bud: Budget): boolean {
  if (!propagate(p, g, bud)) return false;
  if (bud.nodes <= 0 || bud.analyze < 0) return false;
  const cell = chooseCell(p, g);
  if (cell < 0) return true;
  bud.nodes--;
  for (let t = 0; t < 2; t++) {
    const v = t === 0 ? FIL : EMP;
    const g2 = g.slice();
    g2[cell] = v;
    if (search(p, g2, bud)) {
      g.set(g2);
      return true;
    }
    if (bud.nodes <= 0 || bud.analyze < 0) return false;
  }
  return false;
}

function parseClue(s: string): number[] {
  const out: number[] = [];
  if (s.length === 0) return out;
  const t = s.split(/\s+/);
  for (let i = 0; i < t.length; i++) {
    const v = parseInt(t[i], 10);
    if (!Number.isNaN(v) && v > 0) out.push(v);
  }
  return out;
}

function parsePuzzle(text: string): Puzzle | null {
  const parts = text.split("\n");
  const lines: string[] = [];
  for (let i = 0; i < parts.length; i++) lines.push(parts[i].trim());
  while (lines.length > 0 && lines[lines.length - 1].length === 0) lines.pop();
  if (lines.length === 0) return null;
  const head = lines[0].split(/\s+/);
  const w = parseInt(head[0], 10);
  const h = parseInt(head[1], 10);
  if (Number.isNaN(w) || Number.isNaN(h) || w <= 0 || h <= 0) return null;
  if (w >= STRIDE || h >= STRIDE) return null;
  const rowClues: number[][] = [];
  const rowRev: number[][] = [];
  const colClues: number[][] = [];
  const colRev: number[][] = [];
  let idx = 1;
  for (let r = 0; r < h; r++) {
    const cl = parseClue(idx < lines.length ? lines[idx] : "");
    idx++;
    rowClues.push(cl);
    rowRev.push(cl.slice().reverse());
  }
  for (let c = 0; c < w; c++) {
    const cl = parseClue(idx < lines.length ? lines[idx] : "");
    idx++;
    colClues.push(cl);
    colRev.push(cl.slice().reverse());
  }
  return { w: w, h: h, rowClues: rowClues, rowRev: rowRev, colClues: colClues, colRev: colRev };
}

function render(p: Puzzle, g: Uint8Array): string {
  const w = p.w;
  const h = p.h;
  let out = "";
  for (let r = 0; r < h; r++) {
    let line = "";
    const off = r * w;
    for (let c = 0; c < w; c++) line += g[off + c] === FIL ? "#" : ".";
    out += line + "\n";
  }
  return out;
}

function listInstances(dir: string): string[] {
  let names: string[] = [];
  try {
    names = readdirSync(dir);
  } catch {
    return names;
  }
  const dirs: string[] = [];
  for (let i = 0; i < names.length; i++) {
    try {
      if (statSync(join(dir, names[i])).isDirectory()) dirs.push(names[i]);
    } catch {
      // ignore unreadable entries
    }
  }
  dirs.sort();
  return dirs;
}

function main(): void {
  const inputDir = process.env.MAKEFUN_INPUT_DIR || "/input";
  const outputDir = process.env.MAKEFUN_OUTPUT_DIR || "/output";
  const ids = listInstances(inputDir);
  const total = ids.length;
  if (total === 0) return;
  const globalBud: Budget = { nodes: GLOBAL_NODES, analyze: GLOBAL_ANALYZE };
  let remaining = GLOBAL_NODES;
  for (let i = 0; i < total; i++) {
    const id = ids[i];
    const left = total - i;
    let share = Math.floor(remaining / left);
    if (share < 1) share = 1;
    const bud: Budget = { nodes: share, analyze: globalBud.analyze };
    let text = "";
    try {
      text = readFileSync(join(inputDir, id, "puzzle.txt"), "utf8");
    } catch {
      continue;
    }
    const p = parsePuzzle(text);
    if (p === null) continue;
    const g = new Uint8Array(p.w * p.h);
    search(p, g, bud);
    remaining -= share - bud.nodes;
    globalBud.analyze = bud.analyze;
    if (remaining < 0) remaining = 0;
    const target = join(outputDir, id);
    try {
      mkdirSync(target, { recursive: true });
      writeFileSync(join(target, "solution.txt"), render(p, g), "utf8");
    } catch {
      // ignore write failures for this instance
    }
  }
}

main();
