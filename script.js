// ═══════════════════════════════════════════════════════════════════
//  Protein Folding & Denaturation Simulator
//  Architecture: SINGLE persistent PDB model.
//  Bond topology from the PDB parse is NEVER destroyed.
//  We only move atoms in-place → sticks always stay connected.
// ═══════════════════════════════════════════════════════════════════

// ── DOM References ──
const $ = id => document.getElementById(id);
const dom = {
    viewer:     $('viewerContainer'),
    curtain:    $('curtain'),
    water:      $('waterOverlay'),
    log:        $('log'),
    btnPri:     $('btnPrimary'),
    btnSec:     $('btnSecondary'),
    btnWater:   $('btnWater'),
    tempSlider: $('tempSlider'),
    tempVal:    $('tempVal'),
    phSlider:   $('phSlider'),
    phVal:      $('phVal'),
};

function log(msg) {
    const el = document.createElement('div');
    el.className = 'log-line';
    el.textContent = `[${new Date().toLocaleTimeString()}] ${msg}`;
    dom.log.appendChild(el);
    dom.log.scrollTop = dom.log.scrollHeight;
}

// ── Global State ──
let viewer, model, modelAtoms;
let nativeCoords  = [];   // Folded PDB coordinates (cached)
let linearCoords  = [];   // Primary: straight horizontal line
let denatCoords   = [];   // Denatured: random-walk spaghetti
let bondPairs     = [];   // H-bond / disulfide pairs

let currentState   = null; // 'primary' | 'secondary' | 'tertiary' | 'denatured'
let isAnimating    = false;
let sliderDenature = false;
let preDenatState  = null; // remembers state before slider-triggered denaturation

const HYDROPHOBIC = ['ALA','VAL','ILE','LEU','MET','PHE','TYR','TRP','PRO'];

// ── Boot ──
document.addEventListener('DOMContentLoaded', init);

function init() {
    viewer = $3Dmol.createViewer(dom.viewer, {
        backgroundColor: 'black',
        antialias: true
    });

    log('Fetching Myoglobin (1MBA) from RCSB…');

    fetch('https://files.rcsb.org/download/1MBA.pdb')
        .then(r => { if (!r.ok) throw new Error('Fetch failed'); return r.text(); })
        .then(pdb => {
            log('PDB received. Parsing bond topology…');

            // ★ THE KEY: parse once, keep forever.
            model = viewer.addModel(pdb, 'pdb');
            modelAtoms = model.selectedAtoms({});

            // Cache the native folded coordinates
            nativeCoords = modelAtoms.map(a => ({ x: a.x, y: a.y, z: a.z }));

            // Pre-compute the two alternative layouts
            linearCoords = buildLinearLayout();
            denatCoords  = buildDenaturedLayout();

            // Pre-compute stabilizing bond pairs from native positions
            buildBondPairs();

            // Wire up UI
            bindUI();

            // Context-aware hover tooltips
            setupHoverLabels();

            // Start in PRIMARY state
            setCoords(linearCoords);
            applyStyle('primary');
            viewer.zoomTo();
            viewer.render();

            currentState = 'primary';
            const nRes = new Set(modelAtoms.map(a => a.resi)).size;
            log(`Ready: ${modelAtoms.length} atoms, ${nRes} residues. Bond graph intact.`);
        })
        .catch(e => { console.error(e); log('ERROR: ' + e.message); });
}

// ═══════════════════════════════════════════════════════════════════
//  COORDINATE GENERATORS (UNTOUCHED)
// ═══════════════════════════════════════════════════════════════════

function groupByResidue() {
    const map = new Map();
    modelAtoms.forEach((a, i) => {
        if (!map.has(a.resi)) map.set(a.resi, { indices: [], sx: 0, sy: 0, sz: 0 });
        const g = map.get(a.resi);
        g.indices.push(i);
        g.sx += nativeCoords[i].x;
        g.sy += nativeCoords[i].y;
        g.sz += nativeCoords[i].z;
    });
    const sorted = Array.from(map.entries()).sort((a, b) => a[0] - b[0]);
    return sorted.map(([resi, g]) => {
        const n = g.indices.length;
        return { resi, indices: g.indices, cx: g.sx / n, cy: g.sy / n, cz: g.sz / n };
    });
}

function placeResidue(group, newCx, newCy, newCz, coords, scale) {
    group.indices.forEach(i => {
        const dx = (nativeCoords[i].x - group.cx) * scale;
        const dy = (nativeCoords[i].y - group.cy) * scale;
        const dz = (nativeCoords[i].z - group.cz) * scale;
        coords[i] = { x: newCx + dx, y: newCy + dy, z: newCz + dz };
    });
}

function buildLinearLayout() {
    const groups = groupByResidue();
    const coords = new Array(modelAtoms.length);
    const spacing = 5.0;
    const totalLen = (groups.length - 1) * spacing;
    const startX = -totalLen / 2;
    groups.forEach((g, idx) => {
        placeResidue(g, startX + idx * spacing, 0, 0, coords, 0.25);
    });
    return coords;
}

function buildDenaturedLayout() {
    const groups = groupByResidue();
    const coords = new Array(modelAtoms.length);
    let wx = 0, wy = 0, wz = 0;
    groups.forEach(g => {
        const theta = Math.random() * Math.PI * 2;
        const phi   = Math.acos(2 * Math.random() - 1);
        const r     = 4.2;
        wx += r * Math.sin(phi) * Math.cos(theta);
        wy += r * Math.sin(phi) * Math.sin(theta);
        wz += r * Math.cos(phi);
        wx *= 0.95;
        wy *= 0.95;
        wz *= 0.95;
        placeResidue(g, wx, wy, wz, coords, 0.25);
    });
    return coords;
}

// ═══════════════════════════════════════════════════════════════════
//  COORDINATE APPLICATION (UNTOUCHED)
// ═══════════════════════════════════════════════════════════════════

function setCoords(coords) {
    for (let i = 0; i < modelAtoms.length; i++) {
        modelAtoms[i].x = coords[i].x;
        modelAtoms[i].y = coords[i].y;
        modelAtoms[i].z = coords[i].z;
    }
}

// ═══════════════════════════════════════════════════════════════════
//  STYLE APPLICATION
//  Added: 'secondary' state (cartoon-only, no sticks, + H-bonds)
//  Existing primary/denatured bead logic and tertiary ribbon+stick
//  are IDENTICAL to previous version.
// ═══════════════════════════════════════════════════════════════════

const BLUE   = '#00E5FF';
const ORANGE = '#FF6B00';
const GREY   = '#555555';

function applyStyle(state) {
    // Always clear bond shapes first
    viewer.removeAllShapes();

    // Reset all atoms to invisible
    viewer.setStyle({}, {});

    if (state === 'secondary') {
        // ── Secondary: cartoon ribbons only (helices + sheets visible) ──
        viewer.setStyle({}, {
            cartoon: { color: BLUE, thickness: 0.8 }
        });
        HYDROPHOBIC.forEach(res => {
            viewer.setStyle({ resn: res }, {
                cartoon: { color: ORANGE, thickness: 0.8 }
            });
        });
        // H-bonds visible to show helix stabilization
        drawBondShapes();

    } else if (state === 'tertiary') {
        // ── Tertiary: cartoon ribbon + thin sticks ──
        viewer.setStyle({}, {
            cartoon: { color: BLUE, thickness: 0.8 },
            stick:   { radius: 0.12, color: BLUE }
        });
        HYDROPHOBIC.forEach(res => {
            viewer.setStyle({ resn: res }, {
                cartoon: { color: ORANGE, thickness: 0.8 },
                stick:   { radius: 0.12, color: ORANGE }
            });
        });
        // Draw stabilizing bonds
        drawBondShapes();

    } else {
        // ── Primary / Denatured: bead-on-string ──
        viewer.setStyle({}, {
            stick: { radius: 0.15, color: GREY }
        });
        viewer.setStyle({ atom: 'CA' }, {
            sphere: { radius: 1.8, color: BLUE },
            stick:  { radius: 0.15, color: GREY }
        });
        HYDROPHOBIC.forEach(res => {
            viewer.setStyle({ atom: 'CA', resn: res }, {
                sphere: { radius: 1.8, color: ORANGE },
                stick:  { radius: 0.15, color: GREY }
            });
        });
    }

    viewer.render();
}

// ═══════════════════════════════════════════════════════════════════
//  BOND VISUALIZATION (UNTOUCHED)
// ═══════════════════════════════════════════════════════════════════

function buildBondPairs() {
    bondPairs = [];
    const nArr = [], oArr = [], sgArr = [];

    modelAtoms.forEach((a, i) => {
        if (a.atom === 'N')  nArr.push({ i, resi: a.resi });
        if (a.atom === 'O')  oArr.push({ i, resi: a.resi });
        if (a.atom === 'SG' && a.resn === 'CYS') sgArr.push({ i, resi: a.resi });
    });

    nArr.forEach(n => {
        oArr.forEach(o => {
            if (Math.abs(n.resi - o.resi) < 3) return;
            const dx = nativeCoords[n.i].x - nativeCoords[o.i].x;
            const dy = nativeCoords[n.i].y - nativeCoords[o.i].y;
            const dz = nativeCoords[n.i].z - nativeCoords[o.i].z;
            if (Math.sqrt(dx*dx + dy*dy + dz*dz) < 3.5) {
                bondPairs.push({ a: n.i, b: o.i, type: 'hbond' });
            }
        });
    });

    for (let i = 0; i < sgArr.length; i++) {
        for (let j = i + 1; j < sgArr.length; j++) {
            const dx = nativeCoords[sgArr[i].i].x - nativeCoords[sgArr[j].i].x;
            const dy = nativeCoords[sgArr[i].i].y - nativeCoords[sgArr[j].i].y;
            const dz = nativeCoords[sgArr[i].i].z - nativeCoords[sgArr[j].i].z;
            if (Math.sqrt(dx*dx + dy*dy + dz*dz) < 2.5) {
                bondPairs.push({ a: sgArr[i].i, b: sgArr[j].i, type: 'disulfide' });
            }
        }
    }
    log(`Identified ${bondPairs.length} stabilizing bonds.`);
}

function drawBondShapes() {
    bondPairs.forEach(bp => {
        const isH = bp.type === 'hbond';
        viewer.addCylinder({
            start:   nativeCoords[bp.a],
            end:     nativeCoords[bp.b],
            radius:  isH ? 0.06 : 0.14,
            color:   isH ? '#FFFFFF' : '#FFD700',
            dashed:  isH,
            fromCap: 1,
            toCap:   1
        });
    });
}

// ═══════════════════════════════════════════════════════════════════
//  CONTEXT-AWARE HOVER TOOLTIPS
//  Labels change dynamically based on currentState.
// ═══════════════════════════════════════════════════════════════════

// Porphyrin ring atom names in HEM
const HEME_RING_ATOMS = [
    'C1A','C2A','C3A','C4A','C1B','C2B','C3B','C4B',
    'C1C','C2C','C3C','C4C','C1D','C2D','C3D','C4D',
    'CHA','CHB','CHC','CHD','CMA','CMB','CMC','CMD',
    'CAA','CBA','CGA','CAB','CBB','CAC','CBC','CAD','CBD','CGD',
    'NA','NB','NC','ND','FE',
    'O1A','O2A','O1D','O2D'
];

function getTooltipText(atom) {
    const isHydrophobic = HYDROPHOBIC.includes(atom.resn);
    const polarity = isHydrophobic ? 'Hydrophobic' : 'Hydrophilic';

    // ── Denatured state: everything says "Denaturing..." ──
    if (currentState === 'denatured') {
        return `${atom.resn} ${atom.resi} — Denaturing...`;
    }

    // ── Heme cofactor atoms (secondary + tertiary) ──
    if (atom.resn === 'HEM' && (currentState === 'tertiary' || currentState === 'secondary')) {
        if (atom.atom === 'FE') {
            return `HEM ${atom.resi} — Iron (Heme Cofactor)`;
        }
        return `HEM ${atom.resi} — Porphyrin Ring Carbon | Heme Cofactor`;
    }

    // ── Per-state labels ──
    switch (currentState) {
        case 'primary': {
            // CA spheres → polarity label
            if (atom.atom === 'CA') {
                return `${atom.resn} ${atom.resi} — ${polarity} (C-Alpha)`;
            }
            // Backbone atoms in the sticks
            if (atom.atom === 'N')  return `${atom.resn} ${atom.resi} — Nitrogen (Backbone)`;
            if (atom.atom === 'C')  return `${atom.resn} ${atom.resi} — Carbon (Backbone)`;
            if (atom.atom === 'O')  return `${atom.resn} ${atom.resi} — Oxygen (Backbone)`;
            return `${atom.resn} ${atom.resi} — ${atom.atom}`;
        }

        case 'secondary': {
            // Detect secondary structure type from PDB header assignment
            let ssLabel = 'Loop';
            if (atom.ss === 'h') ssLabel = 'Alpha Helix';
            else if (atom.ss === 's') ssLabel = 'Beta Sheet';
            return `${atom.resn} ${atom.resi} — ${polarity} | ${ssLabel}`;
        }

        case 'tertiary': {
            return `${atom.resn} ${atom.resi} — ${polarity} (C-Alpha Backbone)`;
        }

        default:
            return `${atom.resn} ${atom.resi} — ${atom.atom}`;
    }
}

function setupHoverLabels() {
    let activeLabel = null;

    viewer.setHoverable({}, true,
        // ── onHover ──
        function(atom) {
            if (activeLabel) { viewer.removeLabel(activeLabel); activeLabel = null; }

            const text = getTooltipText(atom);

            activeLabel = viewer.addLabel(text, {
                position: atom,
                backgroundColor: 'rgba(0,0,0,0.80)',
                fontColor: '#ffffff',
                fontSize: 12,
                borderThickness: 1,
                borderColor: '#00E5FF',
                padding: 6,
                showBackground: true
            });
            viewer.render();
        },
        // ── onUnhover ──
        function() {
            if (activeLabel) { viewer.removeLabel(activeLabel); activeLabel = null; }
            viewer.render();
        }
    );

    log('Context-aware hover tooltips enabled.');
}

// ═══════════════════════════════════════════════════════════════════
//  UI WIRING
// ═══════════════════════════════════════════════════════════════════

function bindUI() {
    dom.btnPri.addEventListener('click', () => {
        sliderDenature = false;
        transition('primary');
    });
    dom.btnSec.addEventListener('click', () => {
        sliderDenature = false;
        transition('secondary');
    });
    dom.btnWater.addEventListener('click', () => {
        sliderDenature = false;
        transition('tertiary');
    });

    dom.tempSlider.addEventListener('input', () => {
        dom.tempVal.textContent = dom.tempSlider.value;
        checkStress();
    });
    dom.phSlider.addEventListener('input', () => {
        dom.phVal.textContent = parseFloat(dom.phSlider.value).toFixed(1);
        checkStress();
    });
}

// ═══════════════════════════════════════════════════════════════════
//  STRESSOR THRESHOLD LOGIC
//  Temp ≥ 60°C  OR  pH < 4  OR  pH > 9  → auto-denature
//  Denatures from secondary OR tertiary.
//  Remembers pre-denaturation state for auto-refold.
// ═══════════════════════════════════════════════════════════════════

function checkStress() {
    const t  = parseInt(dom.tempSlider.value);
    const ph = parseFloat(dom.phSlider.value);
    const bad = t >= 60 || ph < 4 || ph > 9;

    if (bad && (currentState === 'tertiary' || currentState === 'secondary') && !isAnimating) {
        preDenatState = currentState;
        sliderDenature = true;
        log(`⚠ Stress exceeded (T=${t}°C, pH=${ph}). Auto-denaturing…`);
        transition('denatured');
    } else if (!bad && sliderDenature && currentState === 'denatured' && !isAnimating) {
        sliderDenature = false;
        log(`✓ Conditions normalized. Re-folding to ${(preDenatState || 'tertiary').toUpperCase()}…`);
        transition(preDenatState || 'tertiary');
    }
}

// ═══════════════════════════════════════════════════════════════════
//  WATER BACKGROUND TOGGLE
//  Adds/removes deep-blue gradient on the 3D viewport and
//  floating particle overlay. ONLY active in tertiary state.
// ═══════════════════════════════════════════════════════════════════

function setWaterBackground(active) {
    if (active) {
        dom.viewer.classList.add('water-active');
        dom.water.classList.add('active');
    } else {
        dom.viewer.classList.remove('water-active');
        dom.water.classList.remove('active');
    }
}

// ═══════════════════════════════════════════════════════════════════
//  CORE TRANSITION ENGINE (GSAP UNTOUCHED)
//  Curtain fade → snap coords → restyle → camera → curtain reveal.
//  The WebGL context is NEVER destroyed or suspended.
// ═══════════════════════════════════════════════════════════════════

function transition(target) {
    if (isAnimating || currentState === target) return;
    isAnimating = true;
    log(`→ ${target.toUpperCase()}…`);

    // Phase 1: fade curtain in
    gsap.to(dom.curtain, {
        opacity: 1,
        duration: 0.35,
        ease: 'power2.inOut',
        onComplete() {
            // Phase 2: snap coordinates (model & bond graph stay intact)
            switch (target) {
                case 'primary':   setCoords(linearCoords);  break;
                case 'secondary': setCoords(nativeCoords);  break;
                case 'tertiary':  setCoords(nativeCoords);  break;
                case 'denatured': setCoords(denatCoords);   break;
            }

            // Phase 3: apply style + render
            applyStyle(target);
            viewer.zoomTo();

            // Phase 3.5: toggle water environment
            setWaterBackground(target === 'tertiary');

            // Phase 4: fade curtain out
            gsap.to(dom.curtain, {
                opacity: 0,
                duration: 0.5,
                ease: 'power2.out',
                onComplete() {
                    currentState = target;
                    isAnimating = false;
                    log(`Stable: ${target.toUpperCase()}.`);
                }
            });
        }
    });
}
