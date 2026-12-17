// Only evaluated on refusal. Sizes describe a fresh instance with retained
// handles discarded; this is an estimate, never an admission check.
const __oomPhases = ['allocator','edge list','adjacency matrix','edge collapse',
    'coboundary columns','Delaunay triangulation','filtration','boundary matrix',
    'cubical cells','cost matrix','transport plan','transport solver',
    'sorted samples','projections','directions','result','input validation',
    'geometric neighborhoods','zigzag interval state','volume optimization',
    'representation grid','ladder matrices','(unused)','catalogue'];
function __oomSize(bytes) {
    const units=['bytes','KiB','MiB','GiB'];
    let u=0; while(bytes>=1024 && u<3) {bytes/=1024;u++;}
    return bytes.toFixed(2)+' '+units[u];
}
function __oomEstimate(details) {
    const {function:fn,input:i,parameters:p,requestedBytes:r}=details;
    const headroom=Math.max(0,details.limitBytes-__oomInitialBytes);
    // Committed pages are NOT live usage. Their sum with the failed request
    // is a conservative pressure observation, not an exact peak calculation.
    const pressure=details.memoryBytes+r;
    const budget=0.5*headroom;
    const limits=details.allocationLimitBytes;
    let n,m,degree=2,working,unit='points per side',law,reference;
    // Representative storage is outside the ordinary edge model.
    if(fn==='ripsPersistence' && p.dims_mask===undefined && (p.maxDim??1)<=1 && (p.maxEdgeLength===Infinity) && p.coeff===2) {
        n=i.points??i.rows;
        // Infinity bounds edges by n*(n-1)/2; the enclosing-radius shortcut
        // can remove some. Radix staging and reduction also occupy memory.
        working=x=>(i.rows?56:48)*x*x+8*(i.dimension??0)*x;
        unit='points';law='Rips edge storage O(n^2), at most n*(n-1)/2 edges; same maxDim<=1, Infinity and coeff=2. Reduction is data dependent.';
        if(p.maxDim===1&&((i.dimension===3)||i.rows)) reference={size:i.rows?4096:8192,limitBytes:2147483648,unit:'points',parameters:'uniform unit-cube cloud, maxDim=1, Infinity, coeff=2; dense Euclidean matrix when applicable'};
    } else if((fn==='cubicalComplex'||fn==='cubicalPersistence') && i.shape?.length>=1 && i.shape.length<=3 && (fn==='cubicalComplex'||p.coeff===2)) {
        const d=i.shape.length; n=i.cells;degree=1;
        working=x=>32*3**d*x;
        unit='grid cells';law='Cubical cell count O(3^d * voxels), fixed dimension and aspect ratio, coeff=2. Reduction fill depends on values; conservative structural model.';
        if(fn==='cubicalPersistence'&&p.construction!=='V'&&d>=2&&i.shape.every(x=>x===i.shape[0])) reference={size:(d===2?4096**2:128**3),limitBytes:2147483648,unit:'grid cells',parameters:'uniform values, construction T, coeff=2, equal grid sides'};
    } else if(fn==='ripsComplex' && p.maxEdgeLength===Infinity && p.maxSimplexDim>=0 && p.maxSimplexDim<=3) {
        n=i.points??i.rows;degree=Math.max(i.rows?2:1,p.maxSimplexDim+1);
        working=x=>{let cells=0,choose=1;for(let k=1;k<=p.maxSimplexDim+1;k++){choose*=Math.max(0,x-k+1)/k;cells+=choose;}return 64*cells+(i.rows?8*x*x:8*x*(i.dimension??1));};
        unit='points';law='Full Rips complex bounded by sum(k=1..maxSimplexDim+1) binomial(n,k) simplices, plus graph and input, at Infinity; fixed maxSimplexDim<=3.';
    } else if(fn==='diagramWasserstein' && i.n>0 && i.m>0) {
        n=i.n;m=i.m;const ratio=m/n;
        working=x=>(x+1)*(ratio*x+1)>16777216?Infinity:64*(x+1)*(ratio*x+1)+512*(1+ratio)*x;
        unit='pairs per source diagram';law='Diagram Wasserstein O((n+1)*(m+1)), finite-pair counts bounded by total pairs, fixed ratio; includes cost matrix, diagonal node and simplex scratch. Existing 16777216-entry cap still applies.';
        if(n===m&&p.order===2&&p.internal_p===Infinity) reference={size:2048,limitBytes:2147483648,unit:'pairs per diagram',parameters:'finite uniform births/lifetimes, order=2, internalP=Infinity'};
    } else if(fn==='persistenceLandscape' && i.gridPoints>0 && p.first>=1 && p.last>=p.first) {
        n=i.gridPoints;degree=1;
        working=x=>8*x*(p.last-p.first+1+2*Math.min(p.last,16)+8)+64*i.pairElements;
        unit='grid points';law='Landscape memory O(gridPoints*levels+pairs), fixed first/last levels and same pairs. Includes output, per-grid work and sort buffers.';
    } else if(fn==='persistenceImage' && i.shape?.every(x=>x>0)) {
        n=i.cells;degree=1;
        working=x=>32*x+64*i.pairElements;
        unit='pixels';law='Persistence image memory O(rows*cols+pairs), fixed aspect ratio and same pairs. Output and per-axis work; double output allowance.';
    }
    if(!working || !(n>0) || !Number.isFinite(r) || !(r>0)) {
        details.estimateMethod='Omitted: data-dependent output size or reduction fill, or missing input dimensions, prevent a whole-input estimate. Input-copy and result-copy ceilings alone do not predict pipeline capacity.';
        return;
    }
    // Invert both the full working-set model and the failed structure's
    // measured pressure under its known degree. Round down, never up.
    const structural=n*Math.min(1,(budget/Math.max(pressure,1))**(1/degree), (limits/r)**(1/degree));
    let lo=0,hi=Math.min(n,structural);
    for(let k=0;k<48;k++) {const mid=(lo+hi)/2;if(working(mid)<=budget)lo=mid;else hi=mid;}
    let fit=Math.floor(lo);
    if(reference) {
        // Cross-check against the same-parameter capacity-benchmark doubling ladder.
        // A measured largest success is a conservative ceiling, not the true
        // maximum. Scaling that reference is still only a model at 64 MiB.
        fit=Math.min(fit,Math.floor(reference.size*(details.limitBytes/reference.limitBytes)**(1/degree)));
        details.capacityReference=reference;
    }
    if(fit<1) {details.estimateMethod=law+' Omitted: fixed inputs or the modeled working set leave no positive retry size.';return;}
    if(i.shape) {
        const factor=(fit/n)**(1/i.shape.length);
        const shape=i.shape.map(x=>Math.max(1,Math.floor(x*factor)));
        fit=shape.reduce((a,b)=>a*b,1);details.estimatedInputShape=shape;
    } else if(m) details.estimatedInputShape=[fit,Math.floor(fit*m/n)];
    if(fit<1 || (details.estimatedInputShape?.some(x=>x<1))) return;
    details.estimatedMaxInput=fit;
    details.estimateUnit=unit;
    details.estimateMethod=law+' Invert requestedBytes and committedBytes pressure with scaling exponent '+degree+'; take the smaller of that and the full working-set model using 50% of fresh-instance headroom, bounded by the single-buffer ceiling'+(reference?' and cross-checked against the 2026-10-17 capacity benchmark at the stated parameters':'')+'. Round down. Discard retained handles first; fragmentation, data-dependent fill and later stages can reduce capacity. Estimate, not a guarantee.';
}
