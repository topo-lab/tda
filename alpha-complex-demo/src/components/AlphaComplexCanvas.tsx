import { useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import type { Simplex } from '@topolab/tda-wasm';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

// Beyond 2x the extra pixels cost fill rate for no visible gain on a line drawing.
const MAX_DPR = 2;

interface CanvasView {
  // CSS pixels: the space everything below is drawn in.
  width: number;
  height: number;
  dpr: number;
}

interface AlphaComplexCanvasProps {
  points: Point3D[];
  simplices: Simplex[];
  showVertices?: boolean;
  showEdges?: boolean;
  showTriangles?: boolean;
  filtrationThreshold?: number;
}

export function AlphaComplexCanvas({
  points,
  simplices,
  showVertices = true,
  showEdges = true,
  showTriangles = true,
  filtrationThreshold = Infinity
}: AlphaComplexCanvasProps) {
  const canvasRef = useRef<HTMLCanvasElement>(null);
  const [rotation, setRotation] = useState({ x: 0.5, y: 0.5 });
  const [view, setView] = useState<CanvasView | null>(null);
  const activeDrag = useRef<{ pointerId: number; x: number; y: number } | null>(null);

  // Follow the canvas's CSS size and the device pixel ratio, so the backing store matches
  // what is on screen rather than a fixed 800x600 bitmap scaled by CSS.
  useLayoutEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;

    const measure = () => {
      const { width, height } = canvas.getBoundingClientRect();
      const dpr = Math.min(window.devicePixelRatio || 1, MAX_DPR);
      setView(prev =>
        prev && prev.width === width && prev.height === height && prev.dpr === dpr
          ? prev
          : { width, height, dpr }
      );
    };
    measure();

    const observer = new ResizeObserver(measure);
    observer.observe(canvas);

    // Moving to a screen with another pixel ratio changes no size, so watch the ratio as well.
    let ratioQuery: MediaQueryList | null = null;
    const onRatioChange = () => {
      measure();
      watchRatio();
    };
    const watchRatio = () => {
      ratioQuery = window.matchMedia(`(resolution: ${window.devicePixelRatio}dppx)`);
      ratioQuery.addEventListener('change', onRatioChange, { once: true });
    };
    watchRatio();

    return () => {
      observer.disconnect();
      ratioQuery?.removeEventListener('change', onRatioChange);
    };
  }, []);

  // Split and bound the simplices once per list; rotation redraws at pointer rate and
  // must not rescan them for every triangle and edge.
  const layers = useMemo(() => {
    const vertices: Simplex[] = [];
    const edges: Simplex[] = [];
    const triangles: Simplex[] = [];
    let maxFiltration = -Infinity;
    let maxEdgeFiltration = -Infinity;
    for (const simplex of simplices) {
      if (simplex.filtration > maxFiltration) maxFiltration = simplex.filtration;
      if (simplex.vertices.length === 1) {
        vertices.push(simplex);
      } else if (simplex.vertices.length === 2) {
        edges.push(simplex);
        if (simplex.filtration > maxEdgeFiltration) maxEdgeFiltration = simplex.filtration;
      } else if (simplex.vertices.length === 3) {
        triangles.push(simplex);
      }
    }
    return { vertices, edges, triangles, maxFiltration, maxEdgeFiltration };
  }, [simplices]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || !view) return;

    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const { width, height, dpr } = view;
    // Resizing clears the bitmap, so only do it when the size changed.
    const pixelWidth = Math.round(width * dpr);
    const pixelHeight = Math.round(height * dpr);
    if (canvas.width !== pixelWidth || canvas.height !== pixelHeight) {
      canvas.width = pixelWidth;
      canvas.height = pixelHeight;
    }
    // Draw in CSS pixels; the transform maps them onto the backing store.
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    const palette = getComputedStyle(canvas);
    const color = (role: string) => palette.getPropertyValue(`--${role}`).trim();

    // Clear canvas
    ctx.fillStyle = color('slate-1');
    ctx.fillRect(0, 0, width, height);

    if (points.length === 0) {
      ctx.fillStyle = color('slate-11');
      ctx.font = '16px sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText('Add points to visualize', width / 2, height / 2);
      return;
    }

    // Fit every preset to a useful portion of the view, including on phones.
    const sceneRadius = Math.max(2, ...points.map(p => Math.hypot(p.x, p.y, p.z)));
    const cameraDistance = sceneRadius * 4;
    // Project 3D to 2D with rotation
    const project = (p: Point3D) => {
      // Apply rotation
      const cosX = Math.cos(rotation.x);
      const sinX = Math.sin(rotation.x);
      const cosY = Math.cos(rotation.y);
      const sinY = Math.sin(rotation.y);

      // Rotate around Y axis
      const x = p.x * cosY - p.z * sinY;
      const z = p.x * sinY + p.z * cosY;
      const y = p.y;

      // Rotate around X axis
      const y2 = y * cosX - z * sinX;
      const z2 = y * sinX + z * cosX;

      // Perspective projection
      const scale = Math.min(width, height) * cameraDistance / (3 * sceneRadius * (z2 + cameraDistance));
      return {
        x: width / 2 + x * scale,
        y: height / 2 - y2 * scale,
        z: z2
      };
    };

    const projectedPoints = points.map(project);

    // Draw triangles (2-simplices) first (background)
    if (showTriangles) {
      layers.triangles
        .filter(s => s.filtration <= filtrationThreshold)
        .forEach(simplex => {
          const [i, j, k] = simplex.vertices;
          const p1 = projectedPoints[i];
          const p2 = projectedPoints[j];
          const p3 = projectedPoints[k];

          // Calculate average depth (could be used for sorting in future)
          const _avgZ = (p1.z + p2.z + p3.z) / 3;
          void _avgZ; // Suppress unused variable warning

          // Opacity based on filtration value (normalized)
          const opacity = 1 - (simplex.filtration / layers.maxFiltration) * 0.5;

          ctx.fillStyle = color('blue-9') + Math.round(opacity * 0.3 * 255).toString(16).padStart(2, '0');
          ctx.strokeStyle = color('blue-9') + Math.round(opacity * 0.5 * 255).toString(16).padStart(2, '0');
          ctx.lineWidth = 1;

          ctx.beginPath();
          ctx.moveTo(p1.x, p1.y);
          ctx.lineTo(p2.x, p2.y);
          ctx.lineTo(p3.x, p3.y);
          ctx.closePath();
          ctx.fill();
          ctx.stroke();
        });
    }

    // Draw edges (1-simplices)
    if (showEdges) {
      layers.edges
        .filter(s => s.filtration <= filtrationThreshold)
        .forEach(simplex => {
          const [i, j] = simplex.vertices;
          const p1 = projectedPoints[i];
          const p2 = projectedPoints[j];

          // Color based on filtration
          const t = simplex.filtration / layers.maxEdgeFiltration;
          const from = color('blue-9').slice(1);
          const to = color('violet-9').slice(1);
          const channel = (offset: number) => Math.round(parseInt(from.slice(offset, offset + 2), 16) * (1 - t) + parseInt(to.slice(offset, offset + 2), 16) * t);
          const [r, g, b] = [channel(0), channel(2), channel(4)];

          ctx.strokeStyle = `rgb(${r}, ${g}, ${b})`;
          ctx.lineWidth = 2;
          ctx.beginPath();
          ctx.moveTo(p1.x, p1.y);
          ctx.lineTo(p2.x, p2.y);
          ctx.stroke();
        });
    }

    // Draw vertices (0-simplices) last (foreground)
    if (showVertices) {
      const visibleVertices = new Set(layers.vertices
        .filter(s => s.filtration <= filtrationThreshold)
        .map(s => s.vertices[0]));
      projectedPoints.forEach((p, i) => {
        if (!visibleVertices.has(i)) return;
        // Flat point colour keeps the geometry legible without decorative shading.
        ctx.fillStyle = color('violet-9');
        ctx.beginPath();
        ctx.arc(p.x, p.y, 6 + points[i].weight, 0, Math.PI * 2);
        ctx.fill();

        // Draw outline
        ctx.strokeStyle = color('violet-8');
        ctx.lineWidth = 2;
        ctx.stroke();

        // Draw label
        ctx.fillStyle = color('slate-12');
        ctx.font = 'bold 12px sans-serif';
        ctx.textAlign = 'center';
        ctx.fillText(i.toString(), p.x, p.y - 12 - points[i].weight);
      });
    }

    // Draw axes
    const axisLength = 100;
    const origin = project({ x: 0, y: 0, z: 0, weight: 0 });
    const xAxis = project({ x: axisLength / 50, y: 0, z: 0, weight: 0 });
    const yAxis = project({ x: 0, y: axisLength / 50, z: 0, weight: 0 });
    const zAxis = project({ x: 0, y: 0, z: axisLength / 50, weight: 0 });

    ctx.lineWidth = 2;

    // X axis (red)
    ctx.strokeStyle = color('red-9');
    ctx.beginPath();
    ctx.moveTo(origin.x, origin.y);
    ctx.lineTo(xAxis.x, xAxis.y);
    ctx.stroke();

    // Y axis (green)
    ctx.strokeStyle = color('green-9');
    ctx.beginPath();
    ctx.moveTo(origin.x, origin.y);
    ctx.lineTo(yAxis.x, yAxis.y);
    ctx.stroke();

    // Z axis (blue)
    ctx.strokeStyle = color('blue-9');
    ctx.beginPath();
    ctx.moveTo(origin.x, origin.y);
    ctx.lineTo(zAxis.x, zAxis.y);
    ctx.stroke();
  }, [points, layers, rotation, showVertices, showEdges, showTriangles, filtrationThreshold, view]);

  const handlePointerDown = (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (activeDrag.current) return;
    e.currentTarget.setPointerCapture(e.pointerId);
    activeDrag.current = { pointerId: e.pointerId, x: e.clientX, y: e.clientY };
  };

  const handlePointerMove = (e: React.PointerEvent<HTMLCanvasElement>) => {
    const drag = activeDrag.current;
    if (!drag || drag.pointerId !== e.pointerId) return;

    const dx = e.clientX - drag.x;
    const dy = e.clientY - drag.y;
    activeDrag.current = { pointerId: e.pointerId, x: e.clientX, y: e.clientY };

    setRotation(prev => ({
      x: prev.x + dy * 0.01,
      y: prev.y + dx * 0.01
    }));
  };

  const handlePointerUp = (e: React.PointerEvent<HTMLCanvasElement>) => {
    if (activeDrag.current?.pointerId === e.pointerId) activeDrag.current = null;
  };

  return (
    <canvas
      ref={canvasRef}
      width={800}
      height={600}
      className="alpha-canvas"
      tabIndex={0}
      role="img"
      aria-label="Alpha complex. Drag or use arrow keys to rotate."
      onPointerDown={handlePointerDown}
      onPointerMove={handlePointerMove}
      onPointerUp={handlePointerUp}
      onPointerCancel={handlePointerUp}
      onLostPointerCapture={handlePointerUp}
      onKeyDown={(event) => {
        if (!['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown'].includes(event.key)) return;
        event.preventDefault();
        setRotation(prev => ({
          x: prev.x + (event.key === 'ArrowDown' ? 0.1 : event.key === 'ArrowUp' ? -0.1 : 0),
          y: prev.y + (event.key === 'ArrowRight' ? 0.1 : event.key === 'ArrowLeft' ? -0.1 : 0),
        }));
      }}
    />
  );
}
