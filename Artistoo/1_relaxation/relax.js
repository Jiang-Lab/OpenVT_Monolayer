// load-simulations.js
let CPM = require("./artistoo-cjs.js")
const fs = require('fs');

const args = require('minimist')(process.argv.slice(2));

function getInput( name, defaultValue, type = undefined ){
    if( !args.hasOwnProperty(name)) return defaultValue
    if( type === "boolean" ){ return true }
    else if( type === "int" ){
        if( args[name][0] == "m" ){
            return -parseInt(args[name].substring(1) )
        }
        return parseInt( args[name] ) 
    } 
    else if (type === "float" ){ return parseFloat( args[name] ) } 
    else { return args[name] }
}

const baseSeed = getInput( "x", 1, "int" )
const NUM_RUNS = 100 // Number of simulation runs to average
const CD = 10 // Cell diameter for normalization
const BURN_IN_TIME = 800
const NORMALIZATION_FACTOR = 155 // Normalize time by this value
const TARGET_NORM_TIME = 10 // We want normalized time to go up to 10
const TOTAL_MCS_AFTER_BURNIN = Math.round(NORMALIZATION_FACTOR * TARGET_NORM_TIME) // 1550
const TARGET_DISTANCE = 9.0 // Target distance in cell diameters (90 pixels / 10)

console.log(`Target: Normalized time up to ${TARGET_NORM_TIME} = ${TOTAL_MCS_AFTER_BURNIN} MCS after burn-in`);
console.log(`Target distance: ${TARGET_DISTANCE} cell diameters (${TARGET_DISTANCE*CD} pixels)`);

// Data storage for all runs
let allRunsData = {
    sim1: [],           // Array of runs, each run is array of {mcs, distance}
    sim2_center: [],    // Array of runs for center cells (1-11)
    sim2_boundary: []   // Array of runs for boundary cells (12-21)
};

// For d90 tracking
let d90Results = [];

// Helper function to make boxes
function makeBox(bottomLeftX, bottomLeftY, w, h ){
    let pixels = []
    for( let xx = 0; xx < w; xx ++ ){
        for( let yy = 0; yy < h; yy ++ ){
            pixels.push( [ bottomLeftX + xx, bottomLeftY + yy ] )
        }
    }
    return pixels
}

// Initialize grid for simulation 1 - EXACTLY like working version
function initializeGridSim1() {
    if (!this.helpClasses.gm) this.addGridManipulator();
    
    const startX = 50, midY = Math.floor(this.C.extents[1]/2);
    for (let i = 0; i < 11; i++) {
        let box = this.makeBox( startX + i * 5, 0, 5, 5 )
        this.gm.assignCellPixels( box, 1 )
    }
}

// Initialize grid for simulation 2
function initializeGridSim2() {
    if (!this.helpClasses.gm) this.addGridManipulator();
    
    const midY = Math.floor(this.C.extents[1]/2);
    
    // Type 1 cells (1-11) - center cells
    const startX1 = 198;
    for (let i = 0; i < 11; i++) {
        let box = this.makeBox( startX1 + i * 5, 0, 5, 5 )
        this.gm.assignCellPixels( box, 1 )
    }
    
    // Type 2 cells (12-21) - boundary cells
    const firstX = startX1 - (5*10)+1; // Left boundary cells
    for (let i = 0; i < 5; i++) {
        let box = this.makeBox( firstX + i * 10, 0, 10, 5 )
        this.gm.assignCellPixels( box, 2 ) // IDs 12-16
    }
    
    const lastX = startX1 + 11*5-1; // Right boundary cells
    for (let i = 0; i < 5; i++) {
        let box = this.makeBox( lastX + i * 10, 0, 10, 5 )
        this.gm.assignCellPixels( box, 2 ) // IDs 17-21
    }
}

// Create configuration for simulation 1 - match working version
function createSim1Config(runSeed) {
    return {
        ndim: 2,
        field_size: [15*CD, 5], // 150x5 as in working version
        conf: {
            seed: runSeed,
            torus: [true, true], // Match working version
            T: 20,
            neighborhood: { order: 2 },
            J: [[0, 10], 
                [10, 20]],
            LAMBDA_V: [0, 2], // Match working version
            V: [0, 2.5*CD], // Initial volume 25
        },
        simsettings: {
            NRCELLS: [11],
            RUNTIME: BURN_IN_TIME + TOTAL_MCS_AFTER_BURNIN,
            STATSOUT: { browser: false, node: true }
        }
    };
}

// Create configuration for simulation 2
function createSim2Config(runSeed) {
    return {
        ndim: 2,
        field_size: [500, 5],
        conf: {
            seed: runSeed,
            torus: [true, true],
            T: 20,
            J: [[0, 10, 10], 
                [10, 20, 20], 
                [10, 20, 20]],
            LAMBDA_V: [0, 2, 2],
            V: [0, 2.5*CD, 5*CD], // Type1: 25, Type2: 50
            neighborhood: { order: 2 },
        },
        simsettings: {
            NRCELLS: [11, 10],
            RUNTIME: BURN_IN_TIME + TOTAL_MCS_AFTER_BURNIN,
            STATSOUT: { browser: false, node: true }
        }
    };
}

// Calculate x-distance between first and last cell and normalize by CD
function calculateNormalizedXDifference(centroids, firstCellId, lastCellId) {
    if (!centroids[firstCellId] || !centroids[lastCellId]) {
        return null;
    }
    
    const dx = centroids[lastCellId][0] - centroids[firstCellId][0];
    const dy = centroids[lastCellId][1] - centroids[firstCellId][1];
    
    return Math.sqrt(dx*dx + dy*dy) / CD;
}

// Run a single simulation and collect ALL data from it
async function runSingleSimulation(config, initializeFunc, simType, runIndex) {
    console.log(`  Run ${runIndex + 1}/${NUM_RUNS} for ${simType}...`);
    
    return new Promise((resolve) => {
        let steps = 0;
        const totalSteps = config.simsettings.RUNTIME;
        let runData = {
            sim1: [],        // For sim1 data
            center: [],      // For sim2 center cells (1-11)
            boundary: [],    // For sim2 boundary cells (12-21)
            d90Reached: false,
            d90Time: null
        };
        let burnInComplete = false;
        let lastLoggedPercent = -1;
        
        const sim = new CPM.Simulation(config, {
            initializeGrid: initializeFunc,
            makeBox: makeBox
        });
        
        // Run the simulation step by step
        function step() {
            // Take a step
            sim.step();
            steps++;
            
            // Log progress every 10%
            const percentComplete = Math.floor((steps / totalSteps) * 10) * 10;
            if (percentComplete > lastLoggedPercent && percentComplete % 10 === 0) {
                console.log(`    ${simType} run ${runIndex + 1}: ${percentComplete}% complete (${steps}/${totalSteps} steps)`);
                lastLoggedPercent = percentComplete;
            }
            
            // Handle burn-in
            if (steps <= BURN_IN_TIME) {
                // At the end of burn-in: change volume and record t=0 for all outputs
                if (steps === BURN_IN_TIME && !burnInComplete) {
                    burnInComplete = true;
                    sim.C.conf.V[1] = 5 * CD;
                    
                    // Record t=0 measurement immediately after volume change, before any further steps
                    const centroids = sim.C.getStat(CPM.CentroidsWithTorusCorrection);
                    
                    if (simType === "sim1") {
                        const normXDiff = calculateNormalizedXDifference(centroids, 1, 11);
                        if (normXDiff !== null) {
                            runData.sim1.push({ mcs: 0, distance: normXDiff });

                            // Check d90 at t=0 (unlikely but handle for completeness)
                            if (!runData.d90Reached && normXDiff >= TARGET_DISTANCE) {
                                runData.d90Reached = true;
                                runData.d90Time = 0;
                                console.log(`      >>> d90 reached at MCS 0 (norm 0.000)`);
                            }
                        }
                    } else if (simType === "sim2") {
                        // Center cells (1-11)
                        const centerNormXDiff = calculateNormalizedXDifference(centroids, 1, 11);
                        if (centerNormXDiff !== null) {
                            runData.center.push({ mcs: 0, distance: centerNormXDiff });
                        }
                        // Boundary cells (12-21)
                        const boundaryNormXDiff = calculateNormalizedXDifference(centroids, 12, 21);
                        if (boundaryNormXDiff !== null) {
                            runData.boundary.push({ mcs: 0, distance: boundaryNormXDiff });
                        }
                    }
                }
                // Don't record any other data during burn-in
            } 
            // Only record data after burn-in is complete
            else if (burnInComplete) {
                // measurement MCS = steps - BURN_IN_TIME
                const adjustedTime = steps - BURN_IN_TIME;
                
                if (adjustedTime <= TOTAL_MCS_AFTER_BURNIN) {
                    const centroids = sim.C.getStat(CPM.CentroidsWithTorusCorrection);
                    
                    if (simType === "sim1") {
                        // For sim1, record normalized x-difference between cells 1 and 11
                        const normXDiff = calculateNormalizedXDifference(centroids, 1, 11);
                        if (normXDiff !== null) {
                            runData.sim1.push({
                                mcs: adjustedTime,
                                distance: normXDiff
                            });
                            
                            // Check for d90 in normalized units (9.0 cell diameters = 90 pixels)
                            if (!runData.d90Reached && normXDiff >= TARGET_DISTANCE) {
                                runData.d90Reached = true;
                                runData.d90Time = adjustedTime;
                                console.log(`      >>> d90 reached at MCS ${adjustedTime} (norm ${(adjustedTime/NORMALIZATION_FACTOR).toFixed(3)})`);
                            }
                        }
                    } else if (simType === "sim2") {
                        // For sim2, record BOTH center and boundary normalized x-differences
                        
                        // Center cells (1-11)
                        const centerNormXDiff = calculateNormalizedXDifference(centroids, 1, 11);
                        if (centerNormXDiff !== null) {
                            runData.center.push({
                                mcs: adjustedTime,
                                distance: centerNormXDiff
                            });
                        }
                        
                        // Boundary cells (12-21)
                        const boundaryNormXDiff = calculateNormalizedXDifference(centroids, 12, 21);
                        if (boundaryNormXDiff !== null) {
                            runData.boundary.push({
                                mcs: adjustedTime,
                                distance: boundaryNormXDiff
                            });
                        }
                    }
                }
            }
            
            // Check if we've reached the end
            if (steps < totalSteps) {
                setImmediate(step);
            } else {
                if (simType === "sim1") {
                    console.log(`    Sim1 run ${runIndex + 1} completed: ${runData.sim1.length} data points`);
                    if (runData.d90Reached) {
                        console.log(`      d90 reached at MCS ${runData.d90Time} (norm ${(runData.d90Time/NORMALIZATION_FACTOR).toFixed(3)})`);
                    }
                } else {
                    console.log(`    Sim2 run ${runIndex + 1} completed: ${runData.center.length} center, ${runData.boundary.length} boundary data points`);
                }
                resolve(runData);
            }
        }
        
        step();
    });
}

// Run multiple simulations and average the results
async function runAveragedSimulations() {
    console.log(`\n=== Starting ${NUM_RUNS} simulation runs ===`);
    console.log(`Base seed: ${baseSeed}`);
    console.log(`Burn-in time: ${BURN_IN_TIME} steps`);
    console.log(`Measurement period: ${TOTAL_MCS_AFTER_BURNIN} MCS (normalized time 0-${TARGET_NORM_TIME})`);
    console.log(`Total steps per simulation: ${BURN_IN_TIME + TOTAL_MCS_AFTER_BURNIN}\n`);
    
    // Run Simulation 1 multiple times
    console.log("=== Simulation 1 (11 cells) ===");
    for (let run = 0; run < NUM_RUNS; run++) {
        const runSeed = baseSeed + run * 1000;
        const config = createSim1Config(runSeed);
        const runData = await runSingleSimulation(config, initializeGridSim1, "sim1", run);
        allRunsData.sim1.push(runData.sim1);
        
        // Store d90 info
        d90Results.push({
            run: run + 1,
            reached: runData.d90Reached,
            time: runData.d90Time
        });
    }
    
    // Run Simulation 2 multiple times
    console.log("\n=== Simulation 2 (11 center cells + 10 boundary cells) ===");
    for (let run = 0; run < NUM_RUNS; run++) {
        const runSeed = baseSeed + 10000 + run * 1000;
        const config = createSim2Config(runSeed);
        
        const runData = await runSingleSimulation(config, initializeGridSim2, "sim2", run);
        allRunsData.sim2_center.push(runData.center);
        allRunsData.sim2_boundary.push(runData.boundary);
    }
}

// Calculate average time to reach d90 (9.0 cell diameters)
function calculateAverageTimeToD90() {
    console.log("\n=== Time to reach d90 (9.0 cell diameters) Analysis ===");
    
    let totalTime = 0;
    let count = 0;
    let times = [];
    
    d90Results.forEach((result) => {
        if (result.reached && result.time !== null) {
            totalTime += result.time;
            times.push(result.time);
            count++;
            console.log(`  Run ${result.run}: reached d90 at MCS ${result.time} (norm ${(result.time/NORMALIZATION_FACTOR).toFixed(3)})`);
        } else {
            console.log(`  Run ${result.run}: never reached d90`);
        }
    });
    
    if (count > 0) {
        const avgTime = totalTime / count;
        const minTime = Math.min(...times);
        const maxTime = Math.max(...times);
        const stdDev = Math.sqrt(times.map(t => Math.pow(t - avgTime, 2)).reduce((a, b) => a + b, 0) / count);
        
        console.log(`\n  Results from ${count} runs:`);
        console.log(`  Average MCS to d90: ${avgTime.toFixed(1)} ± ${stdDev.toFixed(1)}`);
        console.log(`  Average normalized time: ${(avgTime/NORMALIZATION_FACTOR).toFixed(3)}`);
        console.log(`  Range: ${minTime} - ${maxTime} MCS (${(minTime/NORMALIZATION_FACTOR).toFixed(3)} - ${(maxTime/NORMALIZATION_FACTOR).toFixed(3)})`);
        console.log(`  Expected: ~155 MCS (normalized 1.0) from normalization factor`);
        
        if (Math.abs(avgTime - 155) < 10) {
            console.log(`  ✅ Good match! Within 10 MCS of expected.`);
        } else if (avgTime < 155) {
            console.log(`  ⚠️  Running ${(155 - avgTime).toFixed(1)} MCS faster than expected`);
        } else {
            console.log(`  ⚠️  Running ${(avgTime - 155).toFixed(1)} MCS slower than expected`);
        }
    } else {
        console.log(`  No runs reached d90`);
    }
}

// Average data across runs for CSV export
function averageData(dataRuns) {
    if (dataRuns.length === 0 || dataRuns[0].length === 0) return [];
    
    const maxMCS = Math.max(...dataRuns.map(run => 
        run.length > 0 ? run[run.length - 1].mcs : 0
    ));
    
    const averagedData = [];
    
    // Start from mcs = 0 to include the t=0 measurement
    for (let mcs = 0; mcs <= maxMCS; mcs++) {
        let sum = 0;
        let count = 0;
        
        for (const run of dataRuns) {
            const point = run.find(p => p.mcs === mcs);
            if (point) {
                sum += point.distance;
                count++;
            }
        }
        
        if (count > 0) {
            averagedData.push({
                mcs: mcs,
                distance: sum / count
            });
        }
    }
    
    return averagedData;
}

// Export CSV with distances normalized by cell diameter
function exportNormalizedCSV(filename, data, valueColumnName) {
    if (data.length === 0) {
        console.log(`Warning: No data for ${filename}`);
        return;
    }
    
    let csv = `Normalized_Time\t${valueColumnName}\n`;
    data.forEach(point => {
        const normalizedTime = point.mcs / NORMALIZATION_FACTOR;
        // Distance is already normalized by CD in calculateNormalizedXDifference
        csv += `${normalizedTime.toFixed(16)}\t${point.distance.toFixed(4)}\n`;
    });
    
    fs.writeFileSync(filename, csv);
    console.log(`\nExported ${filename}:`);
    console.log(`  First: norm time ${(data[0].mcs/NORMALIZATION_FACTOR).toFixed(4)}, distance ${data[0].distance.toFixed(4)} cell diameters`);
    console.log(`  Last: norm time ${(data[data.length-1].mcs/NORMALIZATION_FACTOR).toFixed(4)}, distance ${data[data.length-1].distance.toFixed(4)} cell diameters`);
    console.log(`  Total points: ${data.length} (MCS ${data[0].mcs}-${data[data.length-1].mcs})`);
}

// Export averaged data to CSV files
function exportAveragedData() {
    console.log("\n=== Averaging Data Across Runs ===");
    
    const avgSim1 = averageData(allRunsData.sim1);
    const avgSim2Center = averageData(allRunsData.sim2_center);
    const avgSim2Boundary = averageData(allRunsData.sim2_boundary);
    
    console.log(`Sim1 averaged points: ${avgSim1.length}`);
    console.log(`Sim2 Center averaged points: ${avgSim2Center.length}`);
    console.log(`Sim2 Boundary averaged points: ${avgSim2Boundary.length}`);
    
    // Export with distances in cell diameters (normalized by CD)
    exportNormalizedCSV('average_sim1_11_cells.csv', avgSim1, 'Mean_Width_cell_diameters');
    exportNormalizedCSV('average_sim2_11_center_cells.csv', avgSim2Center, 'Mean_Width_cell_diameters');
    exportNormalizedCSV('average_sim2_21_cells.csv', avgSim2Boundary, 'Mean_Width_cell_diameters');
    
    console.log('\nAll CSV files exported successfully!');
    
    calculateAverageTimeToD90();
}

// Main function
async function runAll() {
    const startTime = Date.now();
    
    await runAveragedSimulations();
    exportAveragedData();
    
    const endTime = Date.now();
    const elapsedMinutes = (endTime - startTime) / 60000;
    
    console.log(`\n=== All simulations completed in ${elapsedMinutes.toFixed(2)} minutes ===`);
}

// Run everything
runAll().catch(console.error);
