"use strict";

const artistooBuild = "./build/artistoo-cjs.js";
let CPM = require(artistooBuild);
const fs = require('fs');
const path = require('path');

// ── Parameters ────────────────────────────────────────────────────────────────
const CI_PARAMS = {
    beta: 0.0,
    gamma: 0.0
};
const DIVISION_PARAMS = {
    mean: 2,
    std: 0.4
};
const INITIAL_VOLUME   = 50;        // reference area of the initial cell (px)
const EXPORT_INTERVAL  = 155;       // MCS between snapshots (overwritten by run.sh via sed)
const TARGET_CELLS     = 10000;
const MAX_MCS          = 100000000;
const CONTACT_CHECK_DISTANCE = 1;

// ── Normalization constants ───────────────────────────────────────────────────
const ALPHA_VAL = 0.064935065;
const AVG_CYCLE_MCS = INITIAL_VOLUME / ALPHA_VAL;
const TAU = AVG_CYCLE_MCS;
const R0 = Math.sqrt(INITIAL_VOLUME / Math.PI);

const DIVISION_TRIGGER = "targetVol";

// ── Cell colors (inhibition scheme) ──────────────────────────────────────────
// Matches Dom's pseudocode: c = (a < beta) + 2*(f < gamma)
// c=0 uninhibited, c=1 pressure (a<beta), c=2 surface (f<gamma), c=3 both
const COLORS = {
    UNINHIBITED: '#2C7BB6',   // (44,123,182)  c=0 — not inhibited
    BETA_ONLY:   '#ABD9E9',   // (171,217,233) c=1 — pressure-inhibited (a < beta)
    GAMMA_ONLY:  '#FDAE61',   // (253,174,97)  c=2 — surface-inhibited  (f < gamma)
    BOTH:        '#D7191C'    // (215,25,28)   c=3 — doubly inhibited
};

// Try to load canvas (optional — PNG export silently skipped if absent)
let createCanvas = null;
try {
    createCanvas = require('canvas').createCanvas;
} catch (e) {
    // canvas not installed; PNG export will be skipped
}

// ── Runtime state ─────────────────────────────────────────────────────────────
let sim;
let cellData     = {};
let neighborData = {};
let reachedTarget  = false;
let burninComplete = false;
let logs         = [];

let snapshotIndex = 0;
const timingRows  = [];

// ── Helpers ───────────────────────────────────────────────────────────────────
function addLogMessage(message) {
    const timestamp = new Date().toISOString();
    const logEntry  = `[${timestamp}] ${message}`;
    logs.push(logEntry);
    console.log(logEntry);
}

function saveFile(filename, content) {
    const filePath = path.join(process.cwd(), filename);
    fs.writeFileSync(filePath, content);
    addLogMessage(`Exported: ${filePath}`);
}

function samplePositiveNormal(mean, std) {
    let x;
    do {
        x = mean + std * Math.sqrt(-2 * Math.log(Math.random())) * Math.cos(2 * Math.PI * Math.random());
    } while (x <= 0);
    return x;
}

function getCellCount(C) {
    return Array.from(C.cellIDs()).filter(id => id !== 0).length;
}

// ── Grid / contact helpers ────────────────────────────────────────────────────
function buildGrid(C) {
    const width  = C.extents[0];
    const height = C.extents[1];
    const data   = new Array(width);
    for (let x = 0; x < width; x++) {
        data[x] = new Array(height);
        for (let y = 0; y < height; y++) {
            data[x][y] = C.pixt([x, y]);
        }
    }
    return { data, width, height };
}

const DIRECTIONS = [
    [-1, -1], [-1, 0], [-1, 1],
    [ 0, -1],          [ 0, 1],
    [ 1, -1], [ 1, 0], [ 1, 1]
];

function getSingleCellContacts(cellId, grid, borderPixels) {
    const { data, width, height } = grid;
    const cellBorder = borderPixels[cellId] || [];
    let contacting   = 0;
    const neighborSet = new Set();
    const cid = parseInt(cellId);

    for (const [x, y] of cellBorder) {
        let contactFound = false;
        for (const [dx, dy] of DIRECTIONS) {
            const nx = x + dx, ny = y + dy;
            if (nx >= 0 && nx < width && ny >= 0 && ny < height) {
                const nid = data[nx][ny];
                if (nid > 0 && nid !== cid) {
                    contactFound = true;
                    neighborSet.add(nid);
                    break;
                }
            }
        }
        if (contactFound) contacting++;
    }

    const totalBorder = cellBorder.length;
    return {
        totalBorder,
        contactingPixels: contacting,
        freeFraction: totalBorder > 0 ? (totalBorder - contacting) / totalBorder : 1,
        neighbors: neighborSet.size
    };
}

// grid and borderPixels are optional — if omitted they are built here,
// but callers that already have them should pass them in to avoid rebuilding.
function getCellContacts(C, cellIDsToCheck, grid = null, borderPixels = null) {
    if (!grid)         grid         = buildGrid(C);
    if (!borderPixels) borderPixels = C.getStat(CPM.BorderPixelsByCell);
    const contactData  = {};
    for (const cellId of cellIDsToCheck) {
        contactData[cellId]  = getSingleCellContacts(cellId, grid, borderPixels);
        neighborData[cellId] = contactData[cellId].neighbors;
    }
    return contactData;
}

function flushContactData(contactAnalysis) {
    for (const [id, contacts] of Object.entries(contactAnalysis)) {
        if (cellData[id]) cellData[id].lastContactCheck = contacts;
        neighborData[id] = contacts.neighbors;
    }
}

function initializeCell(C, cellId, kind = 1, targetVolume = INITIAL_VOLUME, grid = null, borderPixels = null) {
    if (!C.cells[cellId]) {
        C.cells[cellId]   = new CPM.Cell(C.conf, kind, cellId, C);
        C.cells[cellId].V = targetVolume;
    }
    C.cells[cellId].V = targetVolume;
    const X            = samplePositiveNormal(DIVISION_PARAMS.mean, DIVISION_PARAMS.std);
    if (!grid)         grid         = buildGrid(C);
    if (!borderPixels) borderPixels = C.getStat(CPM.BorderPixelsByCell);
    const immediateContacts = getSingleCellContacts(cellId, grid, borderPixels);
    cellData[cellId] = {
        targetVol: targetVolume,
        threshold: X * INITIAL_VOLUME,
        inhibited: false,
        lastContactCheck: immediateContacts
    };
    neighborData[cellId] = immediateContacts.neighbors;
    return cellId;
}

// ── Export: final PNG ─────────────────────────────────────────────────────────
function exportFinalPNG(C, cellCount) {
    if (!createCanvas) {
        addLogMessage("PNG export skipped — 'canvas' npm module not available");
        return;
    }

    try {
        const width  = C.extents[0];
        const height = C.extents[1];
        const zoom   = 1;

        const canvas = createCanvas(width * zoom, height * zoom);
        const ctx    = canvas.getContext('2d');

        ctx.fillStyle = '#FFFFFF';
        ctx.fillRect(0, 0, width * zoom, height * zoom);

        const colorMap = {};
        for (const id of Array.from(C.cellIDs()).filter(id => id !== 0)) {
            const data = cellData[id];
            if (!data) {
                colorMap[id] = COLORS.UNINHIBITED;
                continue;
            }
            const volume        = C.getVolume(id);
            const areaRatio     = volume / data.targetVol;
            const freeFraction  = data.lastContactCheck?.freeFraction ?? 1;
            const betaViolated  = areaRatio    < CI_PARAMS.beta;
            const gammaViolated = freeFraction < CI_PARAMS.gamma;

            if      (betaViolated && gammaViolated) colorMap[id] = COLORS.BOTH;
            else if (betaViolated)                  colorMap[id] = COLORS.BETA_ONLY;
            else if (gammaViolated)                 colorMap[id] = COLORS.GAMMA_ONLY;
            else                                    colorMap[id] = COLORS.UNINHIBITED;
        }

        for (let x = 0; x < width; x++) {
            for (let y = 0; y < height; y++) {
                const cellId = C.pixt([x, y]);
                if (cellId > 0) {
                    ctx.fillStyle = colorMap[cellId] || COLORS.UNINHIBITED;
                    ctx.fillRect(x * zoom, y * zoom, zoom, zoom);
                }
            }
        }

        const buffer   = canvas.toBuffer('image/png');
        const filename = `final_state_cells_${cellCount}.png`;
        fs.writeFileSync(path.join(process.cwd(), filename), buffer);
        addLogMessage(`Exported final PNG: ${filename} (${cellCount} cells)`);

    } catch (e) {
        console.error("PNG export error:", e);
    }
}

// ── Export: Roman area-colored PNG (cool-to-warm by cell area) ───────────────
function exportRomanPNG(C, cellCount) {
    if (!createCanvas) {
        addLogMessage("Roman PNG export skipped — 'canvas' npm module not available");
        return;
    }

    try {
        const gridW  = C.extents[0];
        const gridH  = C.extents[1];
        const OUTPUT_W = 8000;
        const OUTPUT_H = 8000;
        const ZOOM   = OUTPUT_W / Math.max(gridW, gridH);  // scale to fit canvas

        // ── Build area map: cellId -> actual pixel area ──────────────────────
        const pixelsByCell = C.getStat(CPM.PixelsByCell);
        const areaMap = {};
        const liveCells = Array.from(C.cellIDs()).filter(id => id !== 0);
        for (const id of liveCells) {
            areaMap[id] = (pixelsByCell[id] || []).length;
        }
        const areas    = Object.values(areaMap);
        const area_min = Math.min(...areas);
        const area_max = Math.max(...areas);

        // ── ParaView cool-to-warm colormap ───────────────────────────────────
        const C_MIN = [59,  76,  192];
        const C_MID = [221, 221, 221];
        const C_MAX = [198, 53,  52];

        // Contrast stretch applied to t before mapping to color. Endpoints
        // (t=0 -> pure C_MIN, t=1 -> pure C_MAX, still driven by the sim's
        // true min/max area) are completely unaffected; only how the interior
        // spreads out changes. gamma=1 is the original linear mapping.
        // gamma<1 pulls values that cluster near the middle (t~0.5, which is
        // most cells early in growth when area variance is still small)
        // outward toward more saturated colors, without touching min/max.
        // Verified against a real render: gamma=0.5 cut the fraction of
        // colony area landing in the pale middle third of the ramp from
        // ~46% down to ~17%.
        const CONTRAST_GAMMA = 0.5;

        function contrastStretch(t, gamma) {
            const d = t - 0.5;
            const sign = d < 0 ? -1 : 1;
            return 0.5 + sign * Math.pow(2 * Math.abs(d), gamma) * 0.5;
        }

        function lerp(a, b, t) {
            return [
                Math.round(a[0] + (b[0]-a[0])*t),
                Math.round(a[1] + (b[1]-a[1])*t),
                Math.round(a[2] + (b[2]-a[2])*t),
            ];
        }
        function coolToWarm(t) {
            t = Math.max(0, Math.min(1, t));
            t = contrastStretch(t, CONTRAST_GAMMA);
            return t < 0.5 ? lerp(C_MIN, C_MID, t*2) : lerp(C_MID, C_MAX, (t-0.5)*2);
        }
        function toHex([r,g,b]) {
            return '#'+[r,g,b].map(v=>v.toString(16).padStart(2,'0')).join('');
        }

        // ── Precompute hex color per cell ────────────────────────────────────
        const colorMap = {};
        for (const id of liveCells) {
            const t = area_max > area_min
                ? (areaMap[id] - area_min) / (area_max - area_min)
                : 0.5;
            colorMap[id] = toHex(coolToWarm(t));
        }

        // ── Border edges: thin outline, constant width regardless of zoom ────
        // Instead of blacking out a whole lattice pixel (ZOOM x ZOOM block) at
        // every boundary — which makes the outline thickness scale with ZOOM
        // and look chunky/jagged on the blocky CPM pixel shapes — we fill each
        // cell fully with its color, then stroke a single thin path along the
        // true cell-boundary edges on top. Border width is a fixed number of
        // output pixels, so it stays a clean, uniform wrap around each cell
        // no matter how large ZOOM is.
        const BORDER_WIDTH_PX = 3;   // output px; tune for thicker/thinner outline

        const DIRS = [
            // [dx, dy, edge-in-output-space-as-a-function-of-lattice-cell (x,y)]
            [-1, 0], [1, 0], [0, -1], [0, 1],
        ];

        // ── Draw ──────────────────────────────────────────────────────────────
        const canvas = createCanvas(OUTPUT_W, OUTPUT_H);
        const ctx    = canvas.getContext('2d');

        ctx.fillStyle = '#FFFFFF';
        ctx.fillRect(0, 0, OUTPUT_W, OUTPUT_H);

        // Pass 1: fill every cell pixel with its true color (no border baked in)
        for (let x = 0; x < gridW; x++) {
            for (let y = 0; y < gridH; y++) {
                const id = C.pixt([x, y]);
                if (id === 0) continue;
                ctx.fillStyle = colorMap[id] || '#888888';
                ctx.fillRect(x * ZOOM, y * ZOOM, ZOOM, ZOOM);
            }
        }

        // Pass 2: batch every boundary edge into one path, stroke once.
        // Each shared cell-cell edge is added only from the lower-ID side so
        // it isn't drawn twice; cell-background edges are always added since
        // background pixels (id===0) are skipped by the outer loop.
        ctx.beginPath();
        for (let x = 0; x < gridW; x++) {
            for (let y = 0; y < gridH; y++) {
                const id = C.pixt([x, y]);
                if (id === 0) continue;

                for (const [dx, dy] of DIRS) {
                    const nx = x + dx, ny = y + dy;
                    const offGrid = nx < 0 || ny < 0 || nx >= gridW || ny >= gridH;
                    const nid = offGrid ? 0 : C.pixt([nx, ny]);

                    const isEdge = offGrid || nid === 0 || (nid !== id && id < nid);
                    if (!isEdge) continue;

                    // Edge segment in output coordinates, on the shared side
                    // between lattice cell (x,y) and its neighbour (nx,ny).
                    let x0, y0, x1, y1;
                    if (dx === -1)      { x0 = x1 = x * ZOOM;         y0 = y * ZOOM; y1 = (y + 1) * ZOOM; }
                    else if (dx === 1)  { x0 = x1 = (x + 1) * ZOOM;   y0 = y * ZOOM; y1 = (y + 1) * ZOOM; }
                    else if (dy === -1) { y0 = y1 = y * ZOOM;         x0 = x * ZOOM; x1 = (x + 1) * ZOOM; }
                    else                { y0 = y1 = (y + 1) * ZOOM;  x0 = x * ZOOM; x1 = (x + 1) * ZOOM; }

                    ctx.moveTo(x0, y0);
                    ctx.lineTo(x1, y1);
                }
            }
        }
        ctx.strokeStyle = '#000000';
        ctx.lineWidth   = BORDER_WIDTH_PX;
        ctx.lineCap     = 'round';
        ctx.lineJoin    = 'round';
        ctx.stroke();

        const buffer   = canvas.toBuffer('image/png');
        const filename = `roman_${cellCount}cells.png`;
        fs.writeFileSync(path.join(process.cwd(), filename), buffer);
        addLogMessage(`Roman PNG exported: ${filename} (${OUTPUT_W}×${OUTPUT_H}px, zoom=${ZOOM.toFixed(2)}, ${cellCount} cells, area range ${area_min}–${area_max}px, contrast gamma=${CONTRAST_GAMMA}, border=${BORDER_WIDTH_PX}px)`);

    } catch (e) {
        console.error("Roman PNG export error:", e);
    }
}

// ── Export: snapshot CSV ──────────────────────────────────────────────────────
function exportSnapshot(C, mcs) {
    try {
        const pixelsByCell = C.getStat(CPM.PixelsByCell);
        const allCells     = Array.from(C.cellIDs()).filter(id => id !== 0);

        const rows = allCells.map(id => {
            const pixels = pixelsByCell[id] || [];

            let cx = 0, cy = 0;
            if (pixels.length > 0) {
                const sum = pixels.reduce((acc, [px, py]) => [acc[0] + px, acc[1] + py], [0, 0]);
                cx = sum[0] / pixels.length;
                cy = sum[1] / pixels.length;
            }

            const targetVol  = cellData[id]?.targetVol ?? INITIAL_VOLUME;
            const actualVol  = C.getVolume(id);
            const freeFrac   = cellData[id]?.lastContactCheck?.freeFraction ?? 1;

            const x_norm = cx / R0;
            const y_norm = cy / R0;
            const r_norm = Math.sqrt(targetVol / Math.PI) / R0;
            const a_rel  = actualVol / targetVol;

            return `${x_norm.toFixed(6)},${y_norm.toFixed(6)},${r_norm.toFixed(6)},${a_rel.toFixed(6)},${freeFrac.toFixed(6)}`;
        });

        const csv = ["x,y,r,a,f", ...rows].join('\n');
        saveFile(`snapshot_${snapshotIndex}.csv`, csv);

        const t_norm = mcs / TAU;
        timingRows.push(`${snapshotIndex},${t_norm.toFixed(8)}`);

        addLogMessage(`Snapshot ${snapshotIndex} at MCS ${mcs} (t/tau=${t_norm.toFixed(4)}) — ${allCells.length} cells`);
        snapshotIndex++;

    } catch (e) {
        console.error("Snapshot export error:", e);
    }
}

function exportTimingCSV() {
    const csv = ["index,t", ...timingRows].join('\n');
    saveFile("timing.csv", csv);
    addLogMessage(`Timing CSV written (${timingRows.length} entries).`);
}

// ── Simulation setup ──────────────────────────────────────────────────────────
function initializeSimulation() {
    addLogMessage("Initializing simulation...");
    addLogMessage(`Normalization: R0=${R0.toFixed(4)} px  (= sqrt(A*(0)/pi), A*(0)=${INITIAL_VOLUME} px)`);
    addLogMessage(`tau=${TAU.toFixed(1)} MCS  (= A*(0) / alpha)`);

    const config = {
        ndim: 2,
        field_size: [1800, 1800],
        conf: {
            torus: [false, false],
            seed: Math.floor(Math.random() * 1000),
            T: 20,
            J: [[0, 10], [10, 20]],
            LAMBDA_V: [0, 2],
            V: [0, 50],
            ALPHA: [0, ALPHA_VAL],
            CELLS: ["empty", CPM.Cell]
        },
        simsettings: {
            NRCELLS: [1],
            BURNIN: 50,
            RUNTIME: MAX_MCS,
            SAVEIMG: false,
            LOGRATE: 999999
        }
    };

    sim = new CPM.Simulation(config, {

        postMCSListener: function() {
            const C          = this.C;
            const currentMCS = this.time;

            // ── Build grid + border ONCE per MCS ─────────────────────────────
            // Eliminates redundant 1100×1100 scans in getCellContacts,
            // initializeCell, and post-division contact checks.
            let grid         = buildGrid(C);
            let borderPixels = C.getStat(CPM.BorderPixelsByCell);

            // ── Compute liveCells ONCE per MCS ───────────────────────────────
            const liveCells        = Array.from(C.cellIDs()).filter(id => id !== 0);
            const currentCellCount = liveCells.length;

            // ── End-of-burnin ─────────────────────────────────────────────────
            if (!burninComplete && currentMCS >= sim.conf.BURNIN) {
                burninComplete = true;

                for (const id of liveCells) {
                    cellData[id]           = cellData[id] || {};
                    cellData[id].targetVol = INITIAL_VOLUME;
                    C.cells[id].V          = INITIAL_VOLUME;
                    cellData[id].threshold = samplePositiveNormal(
                        DIVISION_PARAMS.mean, DIVISION_PARAMS.std
                    ) * INITIAL_VOLUME;
                }

                const freshContacts = getCellContacts(C, liveCells, grid, borderPixels);
                flushContactData(freshContacts);

                exportSnapshot(C, 0);
                addLogMessage(`Burnin complete. t=0 snapshot exported (${liveCells.length} cell(s)).`);
            }

            if (!burninComplete) return true;

            const relMCS       = currentMCS - sim.conf.BURNIN;
            const isExportStep = (relMCS > 0 && relMCS % EXPORT_INTERVAL === 0);
            const isTerminal   = (currentCellCount >= TARGET_CELLS || currentMCS >= MAX_MCS) && !reachedTarget;

            // ── Contact sweep (reuses grid + border already built above) ──────
            const contactAnalysis = getCellContacts(C, liveCells, grid, borderPixels);
            flushContactData(contactAnalysis);

            // ── Snapshot export ───────────────────────────────────────────────
            if (isExportStep || isTerminal) {
                exportSnapshot(C, relMCS);

                if (isTerminal) {
                    reachedTarget = true;
                    addLogMessage(`Simulation stopped at relMCS ${relMCS} (abs ${currentMCS}) with ${currentCellCount} cells`);
                    exportTimingCSV();
                    exportFinalPNG(C, currentCellCount);
                    exportRomanPNG(C, currentCellCount);
                    return false;
                }
            }

            // ── Growth + division ─────────────────────────────────────────────

            // Pass 1: inhibition
            for (const i of liveCells) {
                if (!cellData[i]) {
                    initializeCell(C, i, 1, INITIAL_VOLUME, grid, borderPixels);
                    addLogMessage(`New cell ${i} initialized`);
                }
                const volume       = C.getVolume(i);
                const contacts     = cellData[i].lastContactCheck;
                const areaRatio    = volume / cellData[i].targetVol;
                const freeFraction = contacts.freeFraction;
                cellData[i].inhibited = (areaRatio < CI_PARAMS.beta) || (freeFraction < CI_PARAMS.gamma);
            }

            // Pass 2: division
            // After each division, rebuild grid+border once so the daughter
            // and parent get accurate post-split contact estimates.
            for (const i of liveCells) {
                if (cellData[i].inhibited) continue;

                const divisionSignal = DIVISION_TRIGGER === "targetVol"
                    ? cellData[i].targetVol
                    : C.getVolume(i);

                if (divisionSignal >= cellData[i].threshold) {
                    const parentTargetVol = cellData[i].targetVol;
                    const newID = this.gm.divideCell(i);

                    if (newID) {
                        const halfTargetVol = parentTargetVol / 2;

                        cellData[i].targetVol = halfTargetVol;
                        C.cells[i].V          = halfTargetVol;
                        cellData[i].threshold = samplePositiveNormal(
                            DIVISION_PARAMS.mean, DIVISION_PARAMS.std
                        ) * INITIAL_VOLUME;

                        // Rebuild once post-division and reuse for daughter init
                        grid         = buildGrid(C);
                        borderPixels = C.getStat(CPM.BorderPixelsByCell);

                        initializeCell(C, newID, 1, halfTargetVol, grid, borderPixels);

                        cellData[i].lastContactCheck     = getSingleCellContacts(i,     grid, borderPixels);
                        cellData[newID].lastContactCheck = getSingleCellContacts(newID, grid, borderPixels);
                        neighborData[i]     = cellData[i].lastContactCheck.neighbors;
                        neighborData[newID] = cellData[newID].lastContactCheck.neighbors;

                        addLogMessage(`Division: ${i} → ${i}(${halfTargetVol.toFixed(2)}px ref) & ${newID}(${halfTargetVol.toFixed(2)}px ref)`);
                    }
                }
            }

            // Pass 3: growth
            for (const i of liveCells) {
                if (!cellData[i].inhibited) {
                    cellData[i].targetVol += ALPHA_VAL;
                    C.cells[i].V = cellData[i].targetVol;
                }
            }

            if (currentMCS % 1000 === 0) {
                addLogMessage(`Progress: relMCS=${relMCS}, cells=${currentCellCount}`);
            }

            return !reachedTarget;
        },

        initializeGrid: function() {
            this.addGridManipulator();
            const centerX = Math.floor(this.C.extents[0] / 2);
            const centerY = Math.floor(this.C.extents[1] / 2);
            const cid = this.gm.seedCellAt(1, [centerX, centerY]);
            initializeCell(this.C, cid, 1, INITIAL_VOLUME);

            addLogMessage(`Founding cell ${cid} seeded. Burnin of ${config.simsettings.BURNIN} MCS will run before t=0 snapshot.`);
            addLogMessage(`R0 = ${R0.toFixed(4)} px — all centroid coordinates in CSVs are divided by this value.`);
        }
    });

    return sim;
}

// ── Run ───────────────────────────────────────────────────────────────────────
function runSimulation() {
    const startTime = Date.now();
    try {
        initializeSimulation();
        addLogMessage("Starting simulation...");
        while (!reachedTarget && sim.time < MAX_MCS) {
            sim.step();
        }
        const totalTime = (Date.now() - startTime) / 1000;
        addLogMessage(`Simulation completed in ${totalTime.toFixed(2)} seconds`);
    } catch (error) {
        addLogMessage(`Simulation error: ${error.message}`);
        console.error(error);
    } finally {
        fs.writeFileSync(path.join(process.cwd(), 'simulation_log.txt'), logs.join('\n'));
    }
}

runSimulation();