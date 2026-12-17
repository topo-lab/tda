// Embedded inside each generated glue instance by patch_memory_glue.mjs.
let __oomLimit = __DEFAULT_LIMIT__;
let __oomEpoch = 0, __oomPoisoned = false, __oomInitialBytes = 0;
let __oomRecovery = () => {};
let __oomCallDepth = 0, __oomFailureContext;
export function __oom_on_recover(callback) { __oomRecovery = callback; }
export function __oom_status() { return {memory:wasm.memory, epoch:__oomEpoch, limitBytes:__oomLimit}; }
function __oomExports(raw) {
    const exports = {...raw};
    for (const [name, fn] of Object.entries(raw)) {
        if (typeof fn !== 'function') continue;
        exports[name] = (...args) => {
            if (__oomPoisoned) {
                if (/free|dealloc/.test(name)) return;
                throw new WebAssembly.RuntimeError('instance already trapped');
            }
            __oomCallDepth++;
            let failure;
            try {
                const result=fn(...args);
                if (__oomPoisoned) throw new WebAssembly.RuntimeError('nested engine call trapped');
                return result;
            }
            catch (error) {
                if (error instanceof WebAssembly.RuntimeError) __oomPoisoned = true;
                failure = error;
            } finally { __oomCallDepth--; }
            throw failure;
        };
    }
    return exports;
}
function __oomBegin() {
    if (__oomPoisoned) throw new WebAssembly.RuntimeError('instance already trapped');
    // A previous fallible reservation may have returned an ordinary error.
    // Clear only the failure marker; Rust exports set their own function id.
    new Uint32Array(wasm.memory.buffer, __oomRecordAddress, 5)[0] = 0;
    new Uint32Array(wasm.memory.buffer, __capacityRecordAddress, 5).fill(0);
}
function __oomCapacity(context, phase, requestedBytes, extra = {}) {
    const memoryBytes = extra.memoryBytes ?? wasm.memory.buffer.byteLength;
    // A recorded allocator failure whose request still fits the declared
    // remaining address space means the host refused expansion before that max.
    // The reached pages are a conservative retry budget, not a discovered
    // permanent browser ceiling. Never infer this from a Layout/JS-copy error.
    const record = new Uint32Array(wasm.memory.buffer, __oomRecordAddress, 5);
    const capacityOverflow = extra.capacityOverflow === true || (phase === 'input-copy' && requestedBytes > 2147483647);
    const growthRefused = !capacityOverflow && phase !== 'output-copy' && record[0] > 0
        && memoryBytes < __oomLimit && requestedBytes <= __oomLimit - memoryBytes;
    const limitBytes = capacityOverflow ? Math.min(__oomLimit,2147483647) : growthRefused ? memoryBytes : __oomLimit;
    const details = {...context, phase, requestedBytes, inUseBytes:null,
        memoryBytes, committedBytes:memoryBytes, limitBytes, declaredMaxBytes:__oomLimit,
        allocationLimitBytes:Math.min(limitBytes,2147483647), ...extra};
    if (extra.elementBytes > 0) details.capacityEstimate = {
        maximumElements: Math.floor(details.allocationLimitBytes / extra.elementBytes),
        method:'Absolute ceiling for this buffer alone; other allocations and fragmentation reduce it. Not a largest-fitting whole-input estimate.'
    };
    __oomEstimate(details);
    const describe = value => JSON.stringify(value,(_key,x)=>typeof x==='number' && !Number.isFinite(x)?String(x):x);
    const remedy = __oomRemedies[context.function] ?? 'Use a smaller input.';
    const ceiling = requestedBytes > 2147483647 ? '; exceeds the wasm32 per-allocation ceiling (just below 2 GiB)' : '';
    // An expansion the standard library refused before its size was checked
    // (the panic hook's record, alignment 0): only a lower bound is known.
    const atLeast = capacityOverflow && extra.alignment === 0 ? 'at least ' : '';
    const refusal = growthRefused ? '; this browser refused to grow WebAssembly memory beyond '+__oomSize(limitBytes)+' (declared maximum '+__oomSize(__oomLimit)+')' : '';
    const fit = details.estimatedMaxInput;
    const estimate = fit ? '. About '+fit.toLocaleString('en-US')+' '+details.estimateUnit+' should fit with these parameters'+(details.estimatedInputShape ? ' (shape '+details.estimatedInputShape.join(' × ')+')' : '')+' in a fresh instance; estimate, not a guarantee' : '. No whole-input fit estimate is available for this stage';
    const error = new RangeError(context.function+': input too large for WebAssembly memory while building '+phase+'; '+atLeast+__oomSize(requestedBytes)+' requested'+ceiling+'; '+__oomSize(details.memoryBytes)+' committed (live usage unknown) of a '+__oomSize(__oomLimit)+' maximum'+refusal+'; input '+describe(context.input)+'; parameters '+describe(context.parameters)+estimate+'. '+remedy);
    error.code='TOO_LARGE'; error.details=details;
    return error;
}
function __oomAllocate(size, align, copies, context) {
    const ptr=Number.isSafeInteger(size) && size>=0 && size<=Math.min(__oomLimit,2147483647) ? wasm.oom_reserve(size/align,align)>>>0 : 0;
    if (!ptr) throw __oomCapacity(context,'input-copy',size,{elements:size/align,elementBytes:align});
    copies.push([ptr,size,align]);
    return ptr;
}
function __oomNormalize(error, context) {
    if (error instanceof WebAssembly.RuntimeError) {
        // A nested user callback may catch a trap while an outer Rust call
        // is still on the stack. Recover only after all old wasm frames exit.
        __oomFailureContext ??= context;
        if (__oomCallDepth) throw error;
        context=__oomFailureContext;
        __oomFailureContext=undefined;
        // Read the poisoned instance before replacing any glue state. Do not
        // call back into it: even the record's address is cached at finalize.
        const record=Array.from(new Uint32Array(wasm.memory.buffer,__oomRecordAddress,5));
        const capacity=Array.from(new Uint32Array(wasm.memory.buffer,__capacityRecordAddress,5));
        const failure=(capacity[0] || capacity[1]) ? __oomCapacity(context,__oomPhases[capacity[3]]??'allocator',capacity[0]+4294967296*capacity[1],{
            capacityOverflow:true,alignment:capacity[2],functionId:record[2],phaseId:capacity[3],memoryBytes:capacity[4]*65536
        }) : record[0] ? __oomCapacity(context,__oomPhases[record[3]]??'allocator',record[0],{
            alignment:record[1],functionId:record[2],phaseId:record[3],memoryBytes:record[4]*65536
        }) : new Error(context.function+': internal WebAssembly trap ('+error.message+'); instance recovered',{cause:error});
        const compiled=wasmModule;
        const start=performance.now();
        __oomPoisoned=false;
        try {
            __wbg_finalize_init(new WebAssembly.Instance(compiled,__wbg_get_imports()),compiled);
        } catch (recoveryError) {
            __oomPoisoned=true;
            throw new Error(context.function+': WebAssembly instance recovery failed',{cause:recoveryError});
        }
        if (failure.details) failure.details.recoveryMilliseconds=performance.now()-start;
        // Memory views, scratch addresses and handles are invalidated before
        // control returns to the caller, including for an internal trap.
        __oomRecovery(wasm.memory);
        throw failure;
    }
    if (error && error.code==='TOO_LARGE') return error.details?.function ? error : __oomCapacity(context,error.details.phase,error.details.requestedBytes,error.details);
    // Existing allocation Result errors are retained only where already free.
    const match=/out of memory allocating (\d+) elements/.exec(error?.message);
    if (match) {
        const record=new Uint32Array(wasm.memory.buffer,__oomRecordAddress,5);
        if(record[0]) return __oomCapacity(context,__oomPhases[record[3]]??'allocator',record[0],{alignment:record[1],functionId:record[2],phaseId:record[3],memoryBytes:record[4]*65536});
    }
    return error;
}
let __oomRecordAddress=0, __capacityRecordAddress=0;
// What a caller of each function can make smaller, in the API's own names.
const __oomRemedies = {
    ripsPersistence:'Use fewer points, a smaller maxEdgeLength or a smaller maxDim.',
    ripsComplex:'Use fewer points, a smaller maxEdgeLength or a smaller maxSimplexDim.',
    ripsVineyard:'Use fewer points or clouds, a smaller maxEdgeLength or a smaller maxDim.',
    cechComplex:'Use fewer points, a smaller maxRadius or a smaller maxSimplexDim.',
    cechPersistence:'Use fewer points, a smaller maxRadius or a smaller maxSimplexDim.',
    delaunayCechComplex:'Use fewer points or a smaller maxRadius.',
    alphaComplex:'Use fewer points or a smaller maxSquaredRadius.',
    alphaPersistence:'Use fewer points or a smaller maxSquaredRadius.',
    coupledAlphaComplex:'Use a smaller maxSquaredRadius or a smaller maxSimplexDim.',
    orderKDelaunayMosaic:'Use fewer points, a smaller k, a smaller maxSquaredRadius or a smaller maxSimplexDim.',
    orderKDelaunayMosaicPersistence:'Use fewer points, a smaller k, a smaller maxSquaredRadius or a smaller maxSimplexDim.',
    witnessComplex:'Use fewer points or landmarks, a smaller maxAlphaSquare or a smaller maxSimplexDim.',
    ellipsoids:'Use fewer points or a smaller neighbors.',
    ripsTypeEllipsoidComplex:'Use fewer points, a smaller maxFiltration or a smaller maxSimplexDim.',
    ripsTypeEllipsoidPersistence:'Use fewer points, a smaller maxFiltration or a smaller maxSimplexDim.',
    ellipsoidalCechComplex:'Use fewer points, a smaller maxRadius or a smaller maxSimplexDim.',
    ellipsoidalCechPersistence:'Use fewer points, a smaller maxRadius or a smaller maxSimplexDim.',
    wings:'Use fewer points.',
    wingComplex:'Use fewer points, a smaller maxEpsilon or a smaller maxSimplexDim.',
    wingPersistence:'Use fewer points, a smaller maxEpsilon or a smaller maxSimplexDim.',
    boxFiltration:'Use fewer points, a smaller maxSteps or a smaller maxSimplexDim.',
    boxFiltrationPersistence:'Use fewer points, a smaller maxSteps or a smaller maxSimplexDim.',
    cubicalComplex:'Use a smaller image or volume.',
    cubicalPersistence:'Use a smaller image or volume.',
    cubicalVineyard:'Use fewer or smaller images.',
    persistence:'Use a smaller complex.',
    prepareComplex:'Use a smaller complex.',
    vineyard:'Use a smaller complex or fewer frames.',
    zigzagPersistence:'Use fewer operations.',
    volumeOptimalCycles:'Use a smaller complex.',
    longPairs:'Use a smaller diagram.',
    bettiNumbers:'Use a smaller diagram.',
    bettiCurve:'Use a smaller diagram or grid.',
    persistenceLandscape:'Use a smaller diagram, a smaller grid or fewer layers.',
    persistenceImage:'Use a smaller diagram or resolution.',
    diagramWasserstein:'Use smaller diagrams.',
    diagramBottleneck:'Use smaller diagrams.',
    intervalApproximation:'Use a shorter ladder (a smaller n) or a smaller filtration.',
    decomposeCL4:'Use a smaller filtration.',
    courseRank:'Use a smaller filtration or a shorter course.',
    ripsThinningModel:'Use fewer points, fewer edgeLengths or a smaller maxSimplexDim.'
};
