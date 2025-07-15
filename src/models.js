import Spline from 'cubic-spline';

import {
    PKParameters,
    mcmcSamplesPK,
    menstrualCycleData,
    modelList,
    availableUnits
} from './modeldata.js';

// Export those values to avoid further upstream importing
export {
    modelList,
    PKParameters,
    availableUnits
};

const menstrualCycleSpline = new Spline(menstrualCycleData['t'], menstrualCycleData['E2']);
const menstrualCycleSplineP05 = new Spline(menstrualCycleData['t'], menstrualCycleData['E2p5']);
const menstrualCycleSplineP95 = new Spline(menstrualCycleData['t'], menstrualCycleData['E2p95']);

/**
 * Generate a curve representing average menstrual cycle with 5th and 95 percentiles
 * @param {number} xMin
 * @param {number} xMax
 * @param {number} nbSteps
 * @param {number} conversionFactor
 * @returns {Object}
 */
export function fillMenstrualCycleCurve(xMin, xMax, nbSteps, conversionFactor = 1.0) {
    let curve = [];
    for (let t = xMin; t <= xMax; t += (xMax - xMin) / (nbSteps - 1)) {
        curve.push({
            Time: t,
            E2: conversionFactor * menstrualCycleSpline.at(((t % 28) + 28) % 28),
            E2p5: conversionFactor * menstrualCycleSplineP05.at(((t % 28) + 28) % 28),
            E2p95: conversionFactor * menstrualCycleSplineP95.at(((t % 28) + 28) % 28)
        });
    }
    return curve;
}

/**
 * Generate the "curve" for target mean levels for transfeminine HRT,
 * based on WPATH SOC 8 + Endocrine Society Guidelines.
 * @param {number} xMin
 * @param {number} xMax
 * @param {number} conversionFactor Conversion factor between units
 */
export function fillTargetRange(xMin, xMax, conversionFactor = 1.0) {
    return [{ time: xMin, lower: conversionFactor * 100, upper: conversionFactor * 200},
            { time: xMax, lower: conversionFactor * 100, upper: conversionFactor * 200}];
}

/**
 * Convenience function for when iterating over model functions
 * @param {function} func
 * @param {number} xMin
 * @param {number} xMax
 * @param {number} nbSteps
 */
export function fillCurve(func, xMin, xMax, nbSteps) {
    let curve = [];
    for (let i = xMin; i <= xMax; i += (xMax - xMin) / (nbSteps - 1)) {
        curve.push({ Time: i, E2: func(i) });
    }
    return curve;
}

// lil bit of ravioli code, but then if we wanted
// to replace this with a more general master PKFunction
// we'd have to add ds=0.0 and d2=0.0 in PKParameters of each esters
// and W for patches and then do the same in mcmcSamplesPK.
// This allows for a little bit more flexibility in the future
// if we want to add more compartments or initial conditions.
// Generalizing too soon is a bad idea.
//
// ...but I could also move on to using dictionaries as arguments
// instead of positional arguments, that would be a good idea.

/**
 * Accessor function for each method
 * @param {number} conversionFactor Conversion factor between units
 */
export function PKFunctions(conversionFactor = 1.0) {
    return {
        'EV im': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['EV im'], T); },
        'EEn im': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['EEn im'], T); },
        'EC im': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['EC im'], T); },
        'EUn im': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['EUn im'], T); },
        'EUn casubq': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['EUn casubq'], T); },
        'EB im': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['EB im'], T); },
        'patch tw': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['patch tw'], T, 3.5); },
        'patch ow': (t, dose, T=Infinity) => { return C3Curve3C(t, conversionFactor * dose, ...PKParameters['patch ow'], T, 7); }
    };
}

/**
 * Accessor function for random (uncertainty) values
 * @param {number} conversionFactor Conversion factor between units
 */
export function PKRandomFunctions(conversionFactor = 1.0) {
    return {
        'EV im': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('EV im', idx), T); },
        'EEn im': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('EEn im', idx), T); },
        'EC im': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('EC im', idx), T); },
        'EUn im': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('EUn im', idx), T); },
        'EUn casubq': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('EUn casubq', idx), T); },
        'EB im': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('EB im', idx), T); },
        'patch tw': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('patch tw', idx), T, 3.5); },
        'patch ow': (t, dose, T=Infinity, idx=null) => { return C3Curve3C(t, conversionFactor * dose, ...randomMCMCSample('patch ow', idx), T, 7); }
    };
}

/**
 * Calculate a given set of multi-doses
 * Offset values of `doses`, `times`, and `types` need to match.
 * @param {number} t time offset for dose calculation
 * @param {Array} doses Dose amounts, in mg
 * @param {Array} times Dosing intervals, in days
 * @param {Array} types Ester/types, see `methodList` for values
 * @param {number} cf conversion factor for conversion from pg/mL to other
 * @param {boolean} random if values need uncertainty applied
 * @param {boolean} intervals true if days are set as interval
 */


export function fillDoses(entries, random=false) {
    return entries.map(d => fillDose(d.dose, d.time, d.model, entries.W ? entries.W : Infinity, random))
}

export function fillDose(dose, time, model, W=Infinity, random=false) {
    
    let params = null;

    if (random === false) {
        params = PKParameters[model];
    } else {
        params = randomMCMCSample(model, random);
    }
    
    return { 
        dose: dose, 
        time: time, 
        c1: params[0], 
        k1: params[1],
        k2: params[2],
        k3: params[3],
        W: W
    };
}


export function C3Curve3CByLabel(dose, model, t0=0, T=Infinity, W=Infinity, random=false) {
    let params = null
    if (random === false) {
        params = PKParameters[model];
    } else {
        params = randomMCMCSample(model, random);
    }
    return C3Curve3C(dose, ...params, t0, T, W);
}

export function C3Curve3C(dose, d, k1, k2, k3, t0=0, T=Infinity, W=Infinity) {
    if (isFinite(T) && T > 0) {
        return (t => dose * C3SteadyState3C(t - t0, T, d, k1, k2, k3, W));
    } else {
        return (t => dose * C3PiecewiseSingleDose3C(t - t0, d, k1, k2, k3, W));
    };
}

export function C3multidose3C(doses=[{dose: 1.0, time: 0.0, c1: 1.0, k1: 0.1, k2: 2.0, k3: 0.5, W: Infinity}], cf=1.0) {
    let funcs = doses.map(dose => C3Curve3C(dose.dose, dose.c1, dose.k1, dose.k2, dose.k3, dose.time, Infinity, dose.W))
    // return doses.reduce((acc, dose) => acc + cf * C3Curve3C(t - dose.time, dose.dose, dose.c1, dose.k1, dose.k2, dose.k3, Infinity, dose.W), 0)
    return (t => funcs.reduce((acc, f) => acc + cf * f(t), 0))
}

// Keep k1 and k2 for splatting PKParameters
export function C3ssAverage3C(dose, T, d, _k1, _k2, k3) {
    return dose * d / k3 / T;
}

export function randomMCMCSample(type, idx=null) {
    if (idx || idx === null) {
        idx = Math.floor(Math.random() * mcmcSamplesPK[type].length);
    }
    return mcmcSamplesPK[type][idx];
}

export function C3SingleDose3C(t, c1, k1, k2, k3, c2 = 0.0, c3 = 0.0) {
    if (t < 0) {
        return 0;
    }

    let ret = 0;

    if (c3 > 0) {
        ret += c3 * Math.exp(-k3 * t);
    }

    if (c2 > 0) {
        if (k2 == k3) {
            ret += c2 * k2 * t * Math.exp(-k2 * t);
        } else {
            ret += c2 * k2 / (k2 - k3) * (Math.exp(-k3 * t) - Math.exp(-k2 * t));
        }
    }

    // When one or more rate is equal the single-dose solution
    // is ill-defined because one or more denominators are zero.
    // In these cases we must first take the limit the recover
    // the correct solution.

    if (c1 > 0) {
        if (k1 == k2 && k2 == k3) {
            ret += c1 * k1 * k1 * t * t * Math.exp(-k1 * t) / 2;
        } else if (k1 == k2 && k2 != k3) {
            ret += c1 * k1 * k1 * (Math.exp(-k3 * t) - Math.exp(-k1 * t) * (1 + (k1 - k3) * t)) / (k1 - k3) / (k1 - k3);
        } else if (k1 != k2 && k1 == k3) {
            ret += c1 * k1 * k2 * (Math.exp(-k2 * t) - Math.exp(-k1 * t) * (1 + (k1 - k2) * t)) / (k1 - k2) / (k1 - k2);
        } else if (k1 != k2 && k2 == k3) {
            ret += c1 * k1 * k2 * (Math.exp(-k1 * t) - Math.exp(-k2 * t) * (1 - (k1 - k2) * t)) / (k1 - k2) / (k1 - k2);
        } else {
            ret += c1 * k1 * k2 * (Math.exp(-k1 * t) / (k1 - k2) / (k1 - k3) - Math.exp(-k2 * t) / (k1 - k2) / (k2 - k3) + Math.exp(-k3 * t) / (k1 - k3) / (k2 - k3));
        }
    }

    if (isNaN(ret)) {
        return 0;
    } else {
        return ret;
    }
}

// Single dose with wear time.
export function C3PiecewiseSingleDose3C(t, d, k1, k2, k3, W=Infinity) {
        if (t <= 0.0) {
            return 0.0;
        } else if ((0 < t) && (t <= W)) {
            return C3SingleDose3C(t, d, k1, k2, k3);
        } else if (t > W) {
            let c2W = C2SingleDose3C(W, d, k1, k2, k3);
            let c3W = C3SingleDose3C(W, d, k1, k2, k3);
            return C3SingleDose3C(t - W, 0.0, k1, k2, k3, c2W, c3W);
        }
}

// Value of the second compartment at time t with initial condition
// dose * d in the first compartment and Ds in the second compartment.
export function C2SingleDose3C(t, c3, k1, k2, _k3, c2 = 0.0) {

    if (t < 0) {
        return 0.0;
    }

    let ret = 0.0;

    if (c2 > 0) {
        ret += c2 * Math.exp(-k2 * t);
    }

    if (c3 > 0) {
        if (k1 === k2) {
            ret += c3 * k1 * t * Math.exp(-k1 * t);
        } else {
            ret += c3 * k1 / (k1 - k2) * (Math.exp(-k2 * t) - Math.exp(-k1 * t));
        }
    }
    return ret;
}

export function C3SteadyState3C(t, T, d, k1, k2, k3, W=Infinity) {
    if (isFinite(W) && W > 0) {
        let esW = C2SingleDose3C(W, d, k1, k2, k3);
        let e2W = C3SingleDose3C(W, d, k1, k2, k3);
    
        let ret = d * k1 * k2 * (
            Math.exp(_logsubexp(-k1 * (t - T * Math.floor(t/T)), -k1 * (t - T * Math.floor((t - W)/T)))) / (1 - Math.exp(-k1 * T)) / (k1 - k2) / (k1 - k3)
          - Math.exp(_logsubexp(-k2 * (t - T * Math.floor(t/T)), -k2 * (t - T * Math.floor((t - W)/T)))) / (1 - Math.exp(-k2 * T)) / (k1 - k2) / (k2 - k3)
          + Math.exp(_logsubexp(-k3 * (t - T * Math.floor(t/T)), -k3 * (t - T * Math.floor((t - W)/T)))) / (1 - Math.exp(-k3 * T)) / (k1 - k3) / (k2 - k3)
        );
    
        ret += esW * k2 / (k2 - k3) * (Math.exp(-k3 * (t - W - T * Math.floor((t - W)/T))) / (1 - Math.exp(-k3 * T)) - Math.exp(-k2 * (t - W - T * Math.floor((t - W)/T))) / (1 - Math.exp(-k2 * T)));
    
        ret += e2W * Math.exp(-k3 * (t - W - T * Math.floor((t - W)/T))) / (1 - Math.exp(-k3 * T));
        
        return ret
    } else {
        return d * k1 * k2 * (Math.exp(-k1 * (t - T * Math.floor(t / T))) / (1 - Math.exp(-k1 * T)) / (k1 - k2) / (k1 - k3) - Math.exp(-k2 * (t - T * Math.floor(t / T))) / (1 - Math.exp(-k2 * T)) / (k1 - k2) / (k2 - k3) + Math.exp(-k3 * (t - T * Math.floor(t / T))) / (1 - Math.exp(-k3 * T)) / (k1 - k3) / (k2 - k3));
    }
}

// Use the 1C approximation to estimate the terminal elimination time
// When k1, k2, k3 are close 5x the minimum k might not be enough
export function terminalEliminationTime3C(_d, k1, k2, k3, nbHalfLives = 5) {
    return nbHalfLives * Math.log(2) * (1 / k1 + 1 / k2 + 1 / k3);
}

function goldenSectionSearch(f, a, b, tolerance = 1e-5, maxIterations = 100) {
    const phi = (1 + Math.sqrt(5)) / 2; // The golden ratio
    let c = b - (b - a) / phi;
    let d = a + (b - a) / phi;

    for (let i = 0; i < maxIterations; i++) {
        if (f(c) < f(d)) {
            b = d;
        } else {
            a = c;
        }

        c = b - (b - a) / phi;
        d = a + (b - a) / phi;
        if (Math.abs(b - a) < tolerance) {
            break;
        }
    }

    return (b + a) / 2;
}

export function getPKQuantities3C(d, k1, k2, k3, W=Infinity) {
    let terminalTime = terminalEliminationTime3C(1.0, k1, k2, k3);
    let Tmax = goldenSectionSearch(t => -C3SingleDose3C(t, 1.0, k1, k2, k3), 0, terminalTime);
    let Cmax = C3SingleDose3C(Tmax, 1.0, k1, k2, k3);
    let Chalf = Cmax / 2;
    let Thalf = goldenSectionSearch(t => (C3SingleDose3C(t, 1.0, k1, k2, k3) - Chalf)**2, Tmax, terminalTime);
    let ThalfAbsorption = goldenSectionSearch(t => (C3SingleDose3C(t, 1.0, k1, k2, k3) - Chalf)**2, 0, Tmax);
    // let Cmax = C3Curve3C(Tmax, 1.0, 1.0, k1, k2, k3);
    // let Chalf = Cmax / 2;
    // let Thalf = goldenSectionSearch(t => (C3Curve3C(t, 1.0, 1.0, k1, k2, k3) - Chalf)**2, Tmax, terminalTime);
    // let ThalfAbsorption = goldenSectionSearch(t => (C3Curve3C(t, 1.0, 1.0, k1, k2, k3) - Chalf)**2, 0, Tmax);
    let halfLife = Thalf - Tmax;
    let halfLifeAbsorption = ThalfAbsorption;
    
    let AUC = d / k3;
    if (isFinite(W) && W > 0) {
        AUC -= d * k2 * Math.exp(-k1 * W) / (k1 - k2) / (k1 - k3)
        AUC += d * k1 * Math.exp(-k2 * W) / (k1 - k2) / (k2 - k3)
        AUC -= d * k1 * k2 / k3 * Math.exp(-k3 * W) / (k1 - k3) / (k2 - k3)
        AUC += C2SingleDose3C(W, d, k1, k2, k3) / k3
        AUC += C3SingleDose3C(W, d, k1, k2, k3) / k3
    }
    
    return { Tmax: Tmax, Cmax: d * Cmax, halfLife: halfLife, halfLifeAbsorption: halfLifeAbsorption, AUC: AUC };
}

export function getPKQuantities(model, W=Infinity) {
    return getPKQuantities3C(...PKParameters[model], W);
}


function _logsubexp(x, y) {
    if (y > x) {
        throw new Error('Invalid input: y should be less than or equal to x');
    }
    else if (x === y) {
        return -Infinity;
    }
    else {
        return x + Math.log(1 - Math.exp(y - x));
    }
}
