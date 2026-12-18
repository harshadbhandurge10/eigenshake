/*
  =====================================================================
  EigenShake – FILE 3 of 3: script.js  →  the BRAIN of the app

  What happens, in order:
    1. Read the building details typed by the user
    2. Build the MASS matrix M and the STIFFNESS matrix K
    3. Find EIGENVALUES and EIGENVECTORS (our own Jacobi method code)
    4. Turn eigenvalues into shaking speeds (frequency f, period T)
    5. Check them against India's earthquake code IS 1893 (Part 1):2016
    6. Show the results: verdict, table, animation, chart, maths steps

  The code is split into 10 numbered parts. Each part has a comment
  explaining it in simple words.
  =====================================================================
*/


/* =====================================================================
   PART 1: FIXED DATA (from IS 1893 (Part 1):2016 and our sample buildings)
   ===================================================================== */

// Soil types. "tc" is the corner period (seconds): the design spectrum stays
// at its peak value (Sa/g = 2.5) for periods between 0.10 s and tc.
// "slope" is used for longer periods: Sa/g = slope / T.
// "what", "test" and "examples" are shown under the soil drop-down.
// N = Standard Penetration Test (SPT) value: engineers hammer a steel tube into
// the ground and count the blows needed to push it 30 cm. More blows = harder soil.
const SOILS = {
  hard: {
    name: "hard soil / rock", tc: 0.40, slope: 1.00,
    what: "Rock, dense gravel, and stiff to hard clay. The ground barely shakes extra during an earthquake.",
    test: "SPT value N above 30.",
    examples: "Rocky and hilly areas, well-packed gravel."
  },
  medium: {
    name: "medium / stiff soil", tc: 0.55, slope: 1.36,
    what: "Firm soils that are neither rock nor soft – the most common type for ordinary buildings.",
    test: "SPT value N between 10 and 30 (or N above 15 for poorly graded sands).",
    examples: "Firm sandy or clayey ground in most towns."
  },
  soft: {
    name: "soft soil", tc: 0.67, slope: 1.67,
    what: "Loose sand and soft clay. It amplifies slow shaking, so more buildings fall in the danger range.",
    test: "SPT value N below 10.",
    examples: "Loose filled land, soft clay near rivers, lakes or the coast."
  }
};

// Seismic zones and their zone factors (how strong earthquakes can be there)
const ZONES = {
  II:  { factor: 0.10, level: "Low" },
  III: { factor: 0.16, level: "Moderate" },
  IV:  { factor: 0.24, level: "Severe" },
  V:   { factor: 0.36, level: "Very severe" }
};

// Machine check: warn if a natural frequency is within ±20% of the machine's
// shaking speed. (A common rule of thumb, NOT a value from the code.)
const MACHINE_MARGIN = 0.20;

// Ready-made sample buildings.
// mass = kg per floor, stiff = million N/m per storey, height = metres per storey
const PRESETS = {
  report:    { floors: 2, mass: 10000, stiff: 20,  height: 3 },
  house:     { floors: 3, mass: 15000, stiff: 25,  height: 3 },
  apartment: { floors: 5, mass: 25000, stiff: 45,  height: 3 },
  flexible:  { floors: 2, mass: 10000, stiff: 1.5, height: 3 },
  // Soft storey: the ground floor (Floor 1) has much weaker columns, like an open parking floor.
  // stiffList gives each floor's column stiffness, from Floor 1 (lowest) upwards.
  softstorey: { floors: 3, mass: 15000, stiff: 30, height: 3, stiffList: [8, 30, 30] }
};


/* =====================================================================
   PART 2: SMALL HELPER FUNCTIONS
   ===================================================================== */

// Rounds a number and adds commas, e.g. fmt(4000.123, 1) → "4,000.1"
function fmt(value, decimals) {
  return Number(value).toLocaleString("en-IN", {
    minimumFractionDigits: decimals,
    maximumFractionDigits: decimals
  });
}

// Makes an n × n matrix filled with zeros
function zeros(n) {
  const matrix = [];
  for (let i = 0; i < n; i++) {
    matrix.push(new Array(n).fill(0));
  }
  return matrix;
}

// Makes the n × n identity matrix I (1s on the diagonal, 0 elsewhere)
function identity(n) {
  const matrix = zeros(n);
  for (let i = 0; i < n; i++) matrix[i][i] = 1;
  return matrix;
}


/* =====================================================================
   PART 3: BUILDING THE MATRICES M AND K
   ===================================================================== */

// MASS MATRIX M: each floor's mass on the diagonal, zeros everywhere else.
function buildMassMatrix(masses) {
  const n = masses.length;
  const M = zeros(n);
  for (let i = 0; i < n; i++) M[i][i] = masses[i];
  return M;
}

// STIFFNESS MATRIX K (the "shear building" model).
// stiffs[i] = stiffness of the columns BELOW floor i (in N/m).
//   Diagonal  K[i][i]   = columns below + columns above that floor
//   Neighbour K[i][i+1] = K[i+1][i] = −(columns between the two floors)
//   Minus sign: the columns pull the neighbouring floor back the other way.
function buildStiffnessMatrix(stiffs) {
  const n = stiffs.length;
  const K = zeros(n);
  for (let i = 0; i < n; i++) {
    const below = stiffs[i];
    const above = (i + 1 < n) ? stiffs[i + 1] : 0;   // the top floor has nothing above
    K[i][i] = below + above;
    if (i + 1 < n) {
      K[i][i + 1] = -stiffs[i + 1];
      K[i + 1][i] = -stiffs[i + 1];
    }
  }
  return K;
}

// MATRIX A = M⁻¹ K. Because M is diagonal, M⁻¹ just divides row i by mass i.
// If all floors have the same mass m, this is simply A = K ÷ m.
function buildMatrixA(K, masses) {
  const n = masses.length;
  const A = zeros(n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      A[i][j] = K[i][j] / masses[i];
    }
  }
  return A;
}


/* =====================================================================
   PART 4: OUR OWN EIGENVALUE SOLVER (the Jacobi method)

   Idea: for a SYMMETRIC matrix S, keep "rotating" it to make the numbers
   off the diagonal smaller and smaller. When they are almost zero, S has
   become the diagonal matrix D of the handbook (D = P⁻¹ S P):
     - the DIAGONAL holds the EIGENVALUES
     - the rotations, multiplied together, give P: its COLUMNS are the
       EIGENVECTORS.
   ===================================================================== */
function jacobiEigen(S) {
  const n = S.length;
  const A = S.map(row => row.slice());   // work on a copy, keep S unchanged
  const V = identity(n);                 // will collect the eigenvectors

  // Total size of the matrix, used to decide when "small enough" is reached
  let total = 0;
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) total += A[i][j] * A[i][j];

  for (let sweep = 0; sweep < 100; sweep++) {
    // Measure what is left off the diagonal
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off <= 1e-26 * total) break;       // practically diagonal: finished

    // Visit every off-diagonal pair (p, q) and rotate it to zero
    for (let p = 0; p < n - 1; p++) {
      for (let q = p + 1; q < n; q++) {
        if (A[p][q] === 0) continue;

        // Choose the rotation angle that makes A[p][q] become 0
        const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
        const c = 1 / Math.sqrt(t * t + 1);   // cos of the angle
        const s = t * c;                      // sin of the angle

        // Rotate columns p and q of A
        for (let k = 0; k < n; k++) {
          const akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - s * akq;
          A[k][q] = s * akp + c * akq;
        }
        // Rotate rows p and q of A
        for (let k = 0; k < n; k++) {
          const apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - s * aqk;
          A[q][k] = s * apk + c * aqk;
        }
        // Apply the same rotation to the eigenvector matrix V
        for (let k = 0; k < n; k++) {
          const vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - s * vkq;
          V[k][q] = s * vkp + c * vkq;
        }
      }
    }
  }

  // Collect the answers: eigenvalue i and its eigenvector (column i of V)
  const pairs = [];
  for (let i = 0; i < n; i++) {
    const vector = [];
    for (let k = 0; k < n; k++) vector.push(V[k][i]);
    pairs.push({ value: A[i][i], vector: vector });
  }
  pairs.sort((a, b) => a.value - b.value);   // smallest eigenvalue first = Mode 1
  return pairs;
}


/* =====================================================================
   PART 5: SOLVING THE BUILDING

   The vibration problem is  K φ = ω² M φ  (same eigenvalues as A = M⁻¹K).
   A = M⁻¹K is not symmetric when the floor masses differ, so we use a
   standard trick: solve the SYMMETRIC matrix  S = M^(-1/2) K M^(-1/2).
   S has exactly the same eigenvalues λ = ω², and the building's mode
   shape is  φ = M^(-1/2) × (eigenvector of S).
   ===================================================================== */
function solveBuilding(masses, stiffs) {
  const n = masses.length;
  const M = buildMassMatrix(masses);
  const K = buildStiffnessMatrix(stiffs);
  const A = buildMatrixA(K, masses);

  // Build the symmetric matrix S
  const S = zeros(n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      S[i][j] = K[i][j] / Math.sqrt(masses[i] * masses[j]);
    }
  }

  const pairs = jacobiEigen(S);

  // Turn every eigenvalue into a "mode" of vibration
  const modes = pairs.map((pair, index) => {
    const lambda = pair.value;                       // λ = ω²
    const omega = Math.sqrt(Math.max(lambda, 0));    // ω = √λ  (rad/s)
    const f = omega / (2 * Math.PI);                 // f = ω ÷ 2π  (Hz)
    const T = 1 / f;                                 // T = 1 ÷ f  (s)

    // Mode shape φ = M^(-1/2) × eigenvector, scaled so Floor 1 = 1
    let shape = pair.vector.map((v, k) => v / Math.sqrt(masses[k]));
    const biggest = Math.max(...shape.map(Math.abs));
    const divider = Math.abs(shape[0]) > 1e-9 * biggest ? shape[0] : biggest;
    shape = shape.map(v => v / divider);

    return { number: index + 1, lambda, omega, f, T, shape };
  });

  // Trace of A (sum of its diagonal) – used to check our answer
  let traceA = 0;
  for (let i = 0; i < n; i++) traceA += A[i][i];

  return { M, K, A, modes, traceA };
}


/* =====================================================================
   PART 6: SAFETY CHECKS
   ===================================================================== */

// Design spectrum value Sa/g of IS 1893 (Part 1):2016 for period T (5% damping)
function spectrumValue(T, soilKey) {
  const soil = SOILS[soilKey];
  if (T < 0.10) return 1 + 15 * T;           // rising part
  if (T <= soil.tc) return 2.5;              // flat peak: strongest shaking
  if (T <= 4.0) return soil.slope / T;       // falling part
  return soil.slope / 4.0;                   // beyond 4 s it stays constant
}

// Is period T inside the peak range (0.10 s to the corner period)?
function inDangerRange(T, soilKey) {
  return T >= 0.10 && T <= SOILS[soilKey].tc;
}

// IS 1893 quick estimate of the main period for RC frame buildings
// without infill walls:  Ta = 0.075 × h^0.75   (h = total height in m)
function codePeriodEstimate(heightMetres) {
  return 0.075 * Math.pow(heightMetres, 0.75);
}

// Checks all modes and returns the verdict with reasons
function runSafetyChecks(modes, soilKey, zoneKey, rpm) {
  const soil = SOILS[soilKey];
  const zone = ZONES[zoneKey];
  const lowHz = 1 / soil.tc;                 // lower edge of the danger range (Hz)
  const reasons = [];
  let warning = false;

  // Earthquake check. The verdict is based on MODE 1 (the fundamental mode),
  // because most of the building's mass moves in Mode 1, so it matters most.
  // (IS 1893's simple method also uses the fundamental period.)
  const mode1 = modes[0];
  const rangeText = `the peak earthquake range for ${soil.name} (${fmt(lowHz, 2)} – 10 Hz)`;
  if (inDangerRange(mode1.T, soilKey)) {
    warning = true;
    reasons.push(`Mode 1 (${fmt(mode1.f, 2)} Hz, T = ${fmt(mode1.T, 3)} s) is inside ${rangeText}.`);
  } else {
    reasons.push(`Mode 1 (${fmt(mode1.f, 2)} Hz, T = ${fmt(mode1.T, 3)} s) is outside ${rangeText}.`);
  }

  // Higher modes inside the range are reported, but they matter less
  const dangerModes = modes.filter(m => m.number > 1 && inDangerRange(m.T, soilKey));
  if (dangerModes.length > 0) {
    reasons.push(`Higher modes (${dangerModes.map(m => "Mode " + m.number).join(", ")}) are also in the range. ` +
      `They usually matter less, because only a small part of the building's mass moves in them.`);
  }

  // Seismic zone message
  let zoneText = `Seismic zone ${zoneKey}: ${zone.level} earthquake hazard (zone factor ${fmt(zone.factor, 2)}).`;
  if (warning && (zoneKey === "IV" || zoneKey === "V")) zoneText += " Strong shaking is possible here, so this needs serious attention.";
  if (warning && zoneKey === "II") zoneText += " Lower hazard here, but still worth improving.";
  reasons.push(zoneText);

  // Machine check
  if (rpm > 0) {
    const machineHz = rpm / 60;               // rpm ÷ 60 = shakes per second
    const close = modes.filter(m => Math.abs(m.f - machineHz) <= MACHINE_MARGIN * machineHz);
    if (close.length > 0) {
      warning = true;
      close.forEach(m => reasons.push(`Machine at ${fmt(rpm, 0)} rpm shakes at ${fmt(machineHz, 2)} Hz – too close to Mode ${m.number} (${fmt(m.f, 2)} Hz). Resonance risk!`));
    } else {
      reasons.push(`Machine at ${fmt(rpm, 0)} rpm shakes at ${fmt(machineHz, 2)} Hz – not within ±20% of any natural frequency.`);
    }
  }

  return { warning, reasons };
}


/* =====================================================================
   PART 7: READING THE USER'S INPUTS
   (Everything below this point only runs inside a web browser.)
   ===================================================================== */

// A shortcut: $("id") finds the element with that id on the page
const $ = id => document.getElementById(id);

// Rebuilds the per-floor table (one row per floor)
function buildFloorTable(floors, mass, stiff) {
  let html = "<tr><th>Floor</th><th>Mass (kg)</th><th>Column stiffness below (million N/m)</th></tr>";
  for (let i = floors; i >= 1; i--) {          // top floor shown first, like a real building
    html += `<tr>
      <td>Floor ${i}${i === 1 ? " (lowest)" : ""}${i === floors ? " (top)" : ""}</td>
      <td><input type="number" class="massInput" data-floor="${i - 1}" min="1" step="any" value="${mass}"></td>
      <td><input type="number" class="stiffInput" data-floor="${i - 1}" min="0.001" step="any" value="${stiff}"></td>
    </tr>`;
  }
  $("floorTable").innerHTML = html;
}

// Shows the explanation of the chosen soil type under the drop-down
function showSoilInfo() {
  const soil = SOILS[$("soil").value];
  $("soilInfo").innerHTML =
    `<b>What it is:</b> ${soil.what}<br>` +
    `<b>How engineers identify it:</b> ${soil.test}<br>` +
    `<b>Examples:</b> ${soil.examples}<br>` +
    `<b>Danger range:</b> periods 0.10 – ${fmt(soil.tc, 2)} s, which means frequencies ${fmt(1 / soil.tc, 2)} – 10 Hz.`;
}

// Fills the boxes with one of the sample buildings
function loadPreset(key) {
  const p = PRESETS[key];
  if (!p) return;                               // "custom": leave the boxes as they are
  $("floors").value = p.floors;
  $("massAll").value = p.mass;
  $("stiffAll").value = p.stiff;
  $("storeyH").value = p.height;
  buildFloorTable(p.floors, p.mass, p.stiff);

  // Some samples have a different stiffness on each floor (for example a weak ground floor)
  if (p.stiffList) {
    document.querySelectorAll(".stiffInput").forEach(box => {
      box.value = p.stiffList[Number(box.dataset.floor)];
    });
    $("floorDetails").open = true;      // open the floor table so the weak floor can be seen
  }
}

// Reads all the boxes and checks that the numbers make sense
function readInputs() {
  const floors = parseInt($("floors").value, 10);
  if (!(floors >= 2 && floors <= 10)) throw new Error("Number of floors must be between 2 and 10.");

  // If the floor count changed, rebuild the table first
  if (document.querySelectorAll(".massInput").length !== floors) {
    buildFloorTable(floors, $("massAll").value, $("stiffAll").value);
  }

  const masses = new Array(floors);
  const stiffs = new Array(floors);
  document.querySelectorAll(".massInput").forEach(box => {
    masses[Number(box.dataset.floor)] = parseFloat(box.value);
  });
  document.querySelectorAll(".stiffInput").forEach(box => {
    stiffs[Number(box.dataset.floor)] = parseFloat(box.value) * 1e6;   // million N/m → N/m
  });

  if (masses.some(m => !(m > 0))) throw new Error("Every floor mass must be a number bigger than 0.");
  if (stiffs.some(k => !(k > 0))) throw new Error("Every column stiffness must be a number bigger than 0.");

  const storeyH = parseFloat($("storeyH").value);
  if (!(storeyH > 0)) throw new Error("Storey height must be a number bigger than 0.");

  const rpm = parseFloat($("rpm").value) || 0;
  if (rpm < 0) throw new Error("Machine speed cannot be negative.");

  return {
    floors, masses, stiffs, storeyH, rpm,
    soil: $("soil").value,
    zone: $("zone").value,
    scale: parseFloat($("stiffScale").value)
  };
}


/* =====================================================================
   PART 8: SHOWING THE RESULTS ON THE PAGE
   ===================================================================== */

// Remembers the latest results so the animation and chart can use them
const state = { result: null, input: null, selectedMode: 0, startTime: performance.now() };

// The main function: runs when "Check my building" is pressed or the slider moves
function analyse() {
  let input;
  try {
    input = readInputs();
    $("errorBox").hidden = true;
  } catch (err) {
    $("errorBox").textContent = "⚠ " + err.message;
    $("errorBox").hidden = false;
    return;
  }

  // Apply the what-if slider to every column stiffness
  const scaledStiffs = input.stiffs.map(k => k * input.scale);
  const result = solveBuilding(input.masses, scaledStiffs);
  const check = runSafetyChecks(result.modes, input.soil, input.zone, input.rpm);

  state.result = result;
  state.input = input;
  if (state.selectedMode >= result.modes.length) state.selectedMode = 0;

  $("results").hidden = false;
  showVerdict(check);
  showResultsTable(result.modes, input.soil);
  showModeButtons(result.modes);
  showMaths(result, input);
  showCodeCheck(result.modes[0], input);
  showExtraMaths(result, input);
  drawChart();
}

// The big SAFE / WARNING box
function showVerdict(check) {
  const box = $("verdict");
  box.className = "verdict " + (check.warning ? "warning" : "safe");
  const title = check.warning ? "⚠ WARNING: resonance risk" : "✓ SAFE: no resonance risk found";
  const advice = check.warning
    ? "<li>How engineers reduce this risk: design the building strong enough for this shaking, add damping, " +
      "or change stiffness or mass to move the frequency out of the range (making it much lower is the idea behind base isolation). " +
      "Use the slider above to see how column strength moves the frequencies.</li>"
    : "";
  box.innerHTML = `<h2>${title}</h2><ul>${check.reasons.map(r => `<li>${r}</li>`).join("")}${advice}</ul>`;
}

// The table of eigenvalues, frequencies and eigenvectors
function showResultsTable(modes, soilKey) {
  let html = `<tr><th>Mode</th><th>Eigenvalue λ = ω²</th><th>ω (rad/s)</th>
              <th>Frequency f (Hz)</th><th>Period T (s)</th><th>Sa/g (IS 1893)</th>
              <th>Eigenvector (mode shape)</th><th>Earthquake check</th></tr>`;
  modes.forEach(m => {
    const danger = inDangerRange(m.T, soilKey);
    html += `<tr>
      <td><b>${m.number}</b></td>
      <td>${fmt(m.lambda, 1)}</td>
      <td>${fmt(m.omega, 2)}</td>
      <td><b>${fmt(m.f, 2)}</b></td>
      <td>${fmt(m.T, 3)}</td>
      <td>${fmt(spectrumValue(m.T, soilKey), 2)}</td>
      <td>(${m.shape.map(v => fmt(v, 3)).join(", ")})</td>
      <td><span class="tag ${danger ? "danger" : "ok"}">${danger ? "In peak range" : "Outside peak range"}</span></td>
    </tr>`;
  });
  $("resultsTable").innerHTML = html;
}

// Turns a matrix into a small HTML table with bracket borders
function matrixHTML(matrix, divideBy, decimals) {
  const rows = matrix.map(row =>
    "<tr>" + row.map(v => `<td>${fmt(v / divideBy, decimals)}</td>`).join("") + "</tr>"
  ).join("");
  return `<table class="matrix">${rows}</table>`;
}

// The step-by-step maths section
function showMaths(result, input) {
  const { M, K, A, modes, traceA } = result;
  const sumLambda = modes.reduce((sum, m) => sum + m.lambda, 0);
  let html = `
    <div class="matrix-row">
      <div class="matrix-block"><p>M – mass matrix (kg)</p>${matrixHTML(M, 1, 0)}</div>
      <div class="matrix-block"><p>K – stiffness matrix (million N/m)</p>${matrixHTML(K, 1e6, 2)}</div>
      <div class="matrix-block"><p>A = M⁻¹K (1/s²)</p>${matrixHTML(A, 1, 1)}</div>
    </div>`;

  if (input.floors === 2) {
    // For 2 floors we can show the handbook method by hand: |A − λI| = 0
    const tr = A[0][0] + A[1][1];
    const det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    const root = Math.sqrt(tr * tr - 4 * det);
    html += `
      <p><b>Step 1 – Characteristic equation</b> (handbook: |A − λI| = 0)</p>
      <div class="math-line">λ² − (trace of A)λ + det(A) = 0</div>
      <div class="math-line">λ² − ${fmt(tr, 1)}λ + ${fmt(det, 1)} = 0</div>
      <p><b>Step 2 – Solve the quadratic</b></p>
      <div class="math-line">λ = (${fmt(tr, 1)} ± √(${fmt(tr, 1)}² − 4 × ${fmt(det, 1)})) ÷ 2</div>
      <div class="math-line">λ₁ = ${fmt((tr - root) / 2, 1)}   and   λ₂ = ${fmt((tr + root) / 2, 1)}</div>
      <p class="hint">Our Jacobi solver gives ${modes.map(m => fmt(m.lambda, 1)).join(" and ")} – the same answer ✓</p>`;
  } else {
    html += `<p>For ${input.floors} floors the characteristic equation has degree ${input.floors}, so the app
      finds the eigenvalues with the <b>Jacobi method</b>: it rotates the matrix step by step until it
      becomes the diagonal matrix D = P⁻¹AP (handbook page 12).</p>`;
  }

  const m1 = modes[0];
  html += `
    <p><b>Step 3 – Shaking speed of Mode 1</b></p>
    <div class="math-line">ω = √λ = √${fmt(m1.lambda, 1)} = ${fmt(m1.omega, 2)} rad/s</div>
    <div class="math-line">f = ω ÷ 2π = ${fmt(m1.f, 2)} Hz</div>
    <div class="math-line">T = 1 ÷ f = ${fmt(m1.T, 3)} s</div>
    <p><b>Check:</b> sum of eigenvalues = ${fmt(sumLambda, 1)} and trace of A = ${fmt(traceA, 1)}
      ${Math.abs(sumLambda - traceA) <= 1e-6 * Math.abs(traceA) ? "✓ they match" : "✗ they do not match"}</p>`;

  $("mathsBox").innerHTML = html;
}

// Compares our Mode 1 period with the quick IS 1893 formula
function showCodeCheck(mode1, input) {
  const h = input.floors * input.storeyH;
  const Ta = codePeriodEstimate(h);
  $("codeCheck").innerHTML = `
    <p>Building height h = ${input.floors} × ${fmt(input.storeyH, 1)} m = <b>${fmt(h, 1)} m</b></p>
    <div class="math-line">IS 1893 quick estimate (RC frame, no infill): Ta = 0.075 × h^0.75 = ${fmt(Ta, 3)} s</div>
    <div class="math-line">Our eigenvalue result for Mode 1: T = ${fmt(mode1.T, 3)} s</div>
    <p class="hint">These are two different methods, so they will not match exactly. If they are in the same
      range, our input values are realistic. A very different result usually means the stiffness or
      mass values are unusual.</p>`;
}


/* =====================================================================
   PART 9: ANIMATION AND CHART (drawn on a <canvas>)
   ===================================================================== */

// Makes the canvas sharp on high-resolution phone screens
function prepareCanvas(canvas) {
  const ratio = window.devicePixelRatio || 1;
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (canvas.width !== Math.round(width * ratio) || canvas.height !== Math.round(height * ratio)) {
    canvas.width = Math.round(width * ratio);
    canvas.height = Math.round(height * ratio);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  return { ctx, width, height };
}

// One button per mode (Mode 1, Mode 2, ...)
function showModeButtons(modes) {
  $("modeButtons").innerHTML = modes.map((m, i) =>
    `<button type="button" data-mode="${i}" class="${i === state.selectedMode ? "active" : ""}">Mode ${m.number} · ${fmt(m.f, 2)} Hz</button>`
  ).join("");
  $("modeButtons").querySelectorAll("button").forEach(btn => {
    btn.addEventListener("click", () => {
      state.selectedMode = Number(btn.dataset.mode);
      showModeButtons(state.result.modes);
    });
  });
  const m = modes[state.selectedMode];
  $("swayCaption").textContent =
    `Mode ${m.number}: eigenvector (${m.shape.map(v => fmt(v, 3)).join(", ")}). ` +
    `Same sign = those floors move the same way; a minus sign = the opposite way. ` +
    `The biggest number shows the floor that moves most. Animation is slowed down to be visible.`;
}

// Draws one frame of the swaying building. Runs about 60 times per second.
function drawSway(now) {
  const canvas = $("swayCanvas");
  if (state.result && !$("results").hidden) {
    const { ctx, width, height } = prepareCanvas(canvas);
    ctx.clearRect(0, 0, width, height);

    const modes = state.result.modes;
    const mode = modes[state.selectedMode];
    const n = mode.shape.length;
    const biggest = Math.max(...mode.shape.map(Math.abs));

    // Slowed-down speed: Mode 1 sways about 0.6 times per second on screen,
    // higher modes faster in the same proportion (capped so it stays readable)
    const visualHz = Math.min(0.6 * mode.f / modes[0].f, 3);
    const t = (now - state.startTime) / 1000;
    const swing = Math.sin(2 * Math.PI * visualHz * t);

    const groundY = height - 30;
    const storeyPx = (groundY - 30) / n;
    const floorW = Math.min(160, width * 0.4);
    const centreX = width / 2;
    const maxShift = Math.min(70, width * 0.18);

    // Positions of the ground (index 0) and every floor
    const points = [{ x: centreX, y: groundY }];
    for (let i = 0; i < n; i++) {
      points.push({
        x: centreX + maxShift * (mode.shape[i] / biggest) * swing,
        y: groundY - storeyPx * (i + 1)
      });
    }

    // Ground line
    ctx.strokeStyle = "#14213D";
    ctx.lineWidth = 5;
    ctx.beginPath();
    ctx.moveTo(centreX - floorW, groundY);
    ctx.lineTo(centreX + floorW, groundY);
    ctx.stroke();

    // Columns: left and right lines joining each level to the next
    ctx.strokeStyle = "#5F6B7D";
    ctx.lineWidth = 4;
    [-1, 1].forEach(side => {
      ctx.beginPath();
      ctx.moveTo(points[0].x + side * floorW * 0.4, points[0].y);
      for (let i = 1; i <= n; i++) ctx.lineTo(points[i].x + side * floorW * 0.4, points[i].y);
      ctx.stroke();
    });

    // Floors: blue slabs with labels
    for (let i = 1; i <= n; i++) {
      ctx.fillStyle = "#2B6CB0";
      ctx.fillRect(points[i].x - floorW / 2, points[i].y - 7, floorW, 14);
      ctx.fillStyle = "#14213D";
      ctx.font = "13px Segoe UI, Arial, sans-serif";
      ctx.textAlign = "left";
      ctx.fillText(`Floor ${i}`, points[i].x + floorW / 2 + 8, points[i].y + 4);
    }
  }
  requestAnimationFrame(drawSway);   // ask the browser to draw the next frame
}

// Draws the danger-range chart with the building's frequencies
function drawChart() {
  if (!state.result) return;
  const canvas = $("chartCanvas");
  const { ctx, width, height } = prepareCanvas(canvas);
  ctx.clearRect(0, 0, width, height);

  const modes = state.result.modes;
  const soil = SOILS[state.input.soil];
  const lowHz = 1 / soil.tc;
  const highHz = 10;
  const machineHz = state.input.rpm / 60;

  // Choose the x-axis range so everything fits
  const biggestHz = Math.max(highHz, ...modes.map(m => m.f), machineHz || 0);
  const maxHz = Math.ceil((biggestHz * 1.1) / 5) * 5;
  const left = 40, right = width - 20, top = 30, bottom = height - 45;
  const xOf = hz => left + (hz / maxHz) * (right - left);

  // Orange danger band
  ctx.fillStyle = "#F2B38F";
  ctx.fillRect(xOf(lowHz), top + 30, xOf(highHz) - xOf(lowHz), bottom - top - 30);
  ctx.fillStyle = "#C24A17";
  ctx.font = "bold 13px Segoe UI, Arial, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText(`Danger range: ${fmt(lowHz, 2)}–10 Hz`, (xOf(lowHz) + xOf(highHz)) / 2, top + 20);

  // X-axis with numbers
  ctx.strokeStyle = "#14213D";
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(left, bottom);
  ctx.lineTo(right, bottom);
  ctx.stroke();
  ctx.fillStyle = "#14213D";
  ctx.font = "12px Segoe UI, Arial, sans-serif";
  const stepHz = maxHz <= 20 ? 2 : 5;
  for (let hz = 0; hz <= maxHz; hz += stepHz) {
    ctx.fillText(String(hz), xOf(hz), bottom + 16);
  }
  ctx.fillText("Frequency (Hz)", (left + right) / 2, bottom + 36);

  // One vertical line per mode (orange = in danger, blue = outside)
  modes.forEach((m, i) => {
    const danger = inDangerRange(m.T, state.input.soil);
    ctx.strokeStyle = danger ? "#C24A17" : "#2B6CB0";
    ctx.lineWidth = 3;
    ctx.setLineDash(danger ? [] : [6, 4]);
    ctx.beginPath();
    ctx.moveTo(xOf(m.f), top + 30);
    ctx.lineTo(xOf(m.f), bottom);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = ctx.strokeStyle;
    ctx.font = "bold 12px Segoe UI, Arial, sans-serif";
    ctx.fillText(`M${m.number}`, xOf(m.f), bottom - 8 - (i % 2) * 16);
  });

  // Machine line (green), if a machine speed was entered
  if (machineHz > 0) {
    ctx.strokeStyle = "#1E7A4C";
    ctx.lineWidth = 3;
    ctx.beginPath();
    ctx.moveTo(xOf(machineHz), top + 30);
    ctx.lineTo(xOf(machineHz), bottom);
    ctx.stroke();
    ctx.fillStyle = "#1E7A4C";
    ctx.fillText("Machine", xOf(machineHz), top + 44);
  }

  $("chartCaption").textContent =
    `Orange band = periods 0.10 s to ${fmt(soil.tc, 2)} s for ${soil.name}, where IS 1893 expects the strongest shaking. ` +
    `M1, M2… are the building's modes (solid orange = inside the band, dashed blue = outside).`;
}


/* =====================================================================
   PART 10: STARTING THE APP (connecting buttons to functions)
   ===================================================================== */
function start() {
  loadPreset("report");                                    // start with our report example
  showSoilInfo();                                          // explain the chosen soil type
  $("soil").addEventListener("change", showSoilInfo);      // update it when the soil changes

  $("preset").addEventListener("change", () => {
    loadPreset($("preset").value);
    $("stiffScale").value = 1;
    $("scaleLabel").textContent = "×1.00";
    if ($("preset").value !== "custom") analyse();
  });

  $("fillBtn").addEventListener("click", () => {
    buildFloorTable(parseInt($("floors").value, 10) || 2, $("massAll").value, $("stiffAll").value);
  });

  // Typing your own values switches the drop-down to "Custom"
  ["floors", "massAll", "stiffAll", "storeyH"].forEach(id =>
    $(id).addEventListener("input", () => { $("preset").value = "custom"; }));
  $("floorTable").addEventListener("input", () => { $("preset").value = "custom"; });

  $("floors").addEventListener("change", () => {
    const n = parseInt($("floors").value, 10);
    if (n >= 2 && n <= 10) buildFloorTable(n, $("massAll").value, $("stiffAll").value);
  });

  $("checkBtn").addEventListener("click", () => {
    analyse();
    $("results").scrollIntoView({ behavior: "smooth" });
  });

  // The slider re-checks the building instantly while it moves
  $("stiffScale").addEventListener("input", () => {
    $("scaleLabel").textContent = "×" + fmt($("stiffScale").value, 2);
    analyse();
  });

  // Changing soil, zone or machine speed updates the results if they are showing
  ["soil", "zone", "rpm"].forEach(id =>
    $(id).addEventListener("change", () => { if (!$("results").hidden) analyse(); }));

  // Redraw the chart if the window size changes (for example, rotating a phone)
  window.addEventListener("resize", drawChart);

  requestAnimationFrame(drawSway);                         // start the animation loop
}

// Run start() only inside a browser (lets us test the maths separately)
if (typeof document !== "undefined") {
  start();
}


/* =====================================================================
   EXTRA PART: DETAILS UNDER THE ZONE AND MACHINE BOXES (Step 2)
   (The soil box already has its own explanation: see showSoilInfo.)
   ===================================================================== */

// Example cities for each seismic zone (IS 1893 (Part 1):2016 zone map)
const ZONE_CITIES = {
  II: "Bengaluru",
  III: "Mumbai, Chennai",
  IV: "Delhi",
  V: "Guwahati"
};

// Shows the hazard level, zone factor and example cities of the chosen zone
function showZoneInfo() {
  const zoneKey = $("zone").value;
  const zone = ZONES[zoneKey];
  $("zoneInfo").innerHTML =
    `<b>Hazard:</b> ${zone.level}<br>` +
    `<b>Zone factor Z:</b> ${fmt(zone.factor, 2)} (strongest expected ground shaking ≈ ${fmt(zone.factor, 2)} g)<br>` +
    `<b>Example cities:</b> ${ZONE_CITIES[zoneKey]}`;
}

// Shows the rpm → Hz conversion for the machine box
function showMachineInfo() {
  const rpm = parseFloat($("rpm").value) || 0;
  $("rpmInfo").innerHTML = rpm > 0
    ? `<b>${fmt(rpm, 0)} rpm ÷ 60 = ${fmt(rpm / 60, 2)} Hz.</b> The app warns if this is within ±20% of any natural frequency.`
    : `<b>No machine:</b> this check is skipped. Example: a motor at 1440 rpm shakes at 24 Hz.`;
}

// Run them when the page opens and whenever the zone or rpm changes
if (typeof document !== "undefined") {
  showZoneInfo();
  showMachineInfo();
  $("zone").addEventListener("change", showZoneInfo);
  $("rpm").addEventListener("input", showMachineInfo);
}


/* =====================================================================
   EXTRA PART 2: MORE HANDBOOK MATHS (inside the "Show more maths" fold-out)
     A. Eigenvectors solved by hand:  (A − λI) x = 0
     B. Orthogonality of the mode shapes
     C. Diagonal form:  D = P⁻¹ A P   (P⁻¹ found with Gauss–Jordan elimination)
   ===================================================================== */

// Multiplies two matrices: (X × Y)
function multiply(X, Y) {
  const n = X.length, m = Y[0].length, inner = Y.length;
  const R = [];
  for (let i = 0; i < n; i++) {
    R.push(new Array(m).fill(0));
    for (let j = 0; j < m; j++) {
      for (let k = 0; k < inner; k++) R[i][j] += X[i][k] * Y[k][j];
    }
  }
  return R;
}

// Finds the inverse of a square matrix with Gauss–Jordan elimination:
// write [ P | I ], use row operations until the left side becomes I,
// then the right side is P⁻¹.
function inverse(P) {
  const n = P.length;
  const aug = P.map((row, i) => [...row, ...identity(n)[i]]);   // [ P | I ]
  for (let col = 0; col < n; col++) {
    // Choose the row with the biggest number in this column (keeps the maths accurate)
    let best = col;
    for (let r = col + 1; r < n; r++) if (Math.abs(aug[r][col]) > Math.abs(aug[best][col])) best = r;
    [aug[col], aug[best]] = [aug[best], aug[col]];
    // Make the pivot equal to 1
    const pivot = aug[col][col];
    for (let j = 0; j < 2 * n; j++) aug[col][j] /= pivot;
    // Make every other number in this column equal to 0
    for (let r = 0; r < n; r++) {
      if (r === col) continue;
      const factor = aug[r][col];
      for (let j = 0; j < 2 * n; j++) aug[r][j] -= factor * aug[col][j];
    }
  }
  return aug.map(row => row.slice(n));                           // the right half is P⁻¹
}

// Rounds tiny leftovers like 0.0000000001 to exactly 0 for display
function clean(M) {
  const biggest = Math.max(...M.flat().map(Math.abs));
  return M.map(row => row.map(v => (Math.abs(v) < 1e-9 * biggest ? 0 : v)));
}

function showExtraMaths(result, input) {
  const { M, A, modes } = result;
  const n = modes.length;
  let html = "";

  // ---------- A. Eigenvectors solved by hand ----------
  html += `<p class="info-title">A. Eigenvectors by hand: (A − λI) x = 0</p>`;
  if (n === 2) {
    html += `<p class="hint">Take x₁ = 1 and use the first row of (A − λI) x = 0:
      (A₁₁ − λ) x₁ + A₁₂ x₂ = 0, so x₂ = −(A₁₁ − λ) ÷ A₁₂.</p>`;
    modes.forEach(m => {
      const a = A[0][0] - m.lambda;           // A₁₁ − λ
      const x2 = -a / A[0][1];
      html += `
        <div class="math-line">Mode ${m.number} (λ = ${fmt(m.lambda, 1)}): (${fmt(A[0][0], 1)} − ${fmt(m.lambda, 1)}) x₁ + (${fmt(A[0][1], 1)}) x₂ = 0</div>
        <div class="math-line">x₂ = −(${fmt(a, 1)}) ÷ (${fmt(A[0][1], 1)}) = ${fmt(x2, 3)}  →  eigenvector (1, ${fmt(x2, 3)}) ✓ same as the table</div>`;
    });
  } else {
    html += `<p>For ${n} floors, (A − λI) x = 0 is a set of ${n} equations for each eigenvalue, so the app
      uses the Jacobi method to find the eigenvectors (shown in the results table). Choose a 2-floor
      building to see this step worked out by hand.</p>`;
  }

  // ---------- B. Orthogonality ----------
  const m1 = modes[0], m2 = modes[1];
  const equalMasses = input.masses.every(v => v === input.masses[0]);
  html += `<p class="info-title">B. Orthogonality of Mode 1 and Mode 2</p>`;
  if (equalMasses) {
    // Equal floors: A is symmetric, so its eigenvectors are perpendicular (dot product = 0)
    const terms = m1.shape.map((v, i) => `${fmt(v, 3)} × ${fmt(m2.shape[i], 3)}`).join(" + ");
    const dot = m1.shape.reduce((s, v, i) => s + v * m2.shape[i], 0);
    html += `<p class="hint">All floors have the same mass, so A is symmetric. The handbook property:
      eigenvectors of a symmetric matrix for different eigenvalues are orthogonal (dot product = 0).</p>
      <div class="math-line">φ₁ · φ₂ = ${terms} = ${fmt(Math.abs(dot) < 1e-9 ? 0 : dot, 3)} ✓</div>`;
  } else {
    // Different masses: the mode shapes are orthogonal "with the mass matrix in between"
    const val = m1.shape.reduce((s, v, i) => s + v * M[i][i] * m2.shape[i], 0);
    const scale = m1.shape.reduce((s, v, i) => s + v * M[i][i] * v, 0);
    html += `<p class="hint">The floor masses are different, so A is not symmetric. The mode shapes are then
      orthogonal with the mass matrix in between: φ₁ᵀ M φ₂ = 0.</p>
      <div class="math-line">φ₁ᵀ M φ₂ = ${fmt(Math.abs(val) < 1e-9 * scale ? 0 : val, 3)} ✓</div>`;
  }

  // ---------- C. Diagonal form D = P⁻¹ A P ----------
  const P = [];
  for (let i = 0; i < n; i++) P.push(modes.map(m => m.shape[i]));    // eigenvectors as columns
  const D = clean(multiply(multiply(inverse(P), A), P));
  html += `<p class="info-title">C. Diagonal form: D = P⁻¹ A P (handbook page 12)</p>
    <p class="hint">P has the eigenvectors as its columns. We find P⁻¹ with Gauss–Jordan elimination
      (our own code) and multiply. The result is diagonal, with the eigenvalues on the diagonal.</p>
    <div class="matrix-row">
      <div class="matrix-block"><p>P (eigenvectors as columns)</p>${matrixHTML(P, 1, 3)}</div>
      <div class="matrix-block"><p>D = P⁻¹ A P</p>${matrixHTML(D, 1, 1)}</div>
    </div>
    <p class="hint">Diagonal = ${modes.map(m => fmt(m.lambda, 1)).join(", ")}: the same eigenvalues as the table ✓</p>`;

  $("extraMaths").innerHTML = html;
}
