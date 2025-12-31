import { useEffect, useRef, useState } from 'react';
import type { SimplexData } from '../alpha_wasm';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

interface AlphaComplexCanvasProps {
  points: Point3D[];
  simplices: SimplexData[];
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
  const [isDragging, setIsDragging] = useState(false);
  const [lastMouse, setLastMouse] = useState({ x: 0, y: 0 });

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;

    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const width = canvas.width;
    const height = canvas.height;

    // Clear canvas
    ctx.fillStyle = '#0f172a';
    ctx.fillRect(0, 0, width, height);

    if (points.length === 0) {
      ctx.fillStyle = '#64748b';
      ctx.font = '16px sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText('Add points to visualize', width / 2, height / 2);
      return;
    }

    // Project 3D to 2D with rotation
    const project = (p: Point3D) => {
      // Apply rotation
      const cosX = Math.cos(rotation.x);
      const sinX = Math.sin(rotation.x);
      const cosY = Math.cos(rotation.y);
      const sinY = Math.sin(rotation.y);

      // Rotate around Y axis
      let x = p.x * cosY - p.z * sinY;
      let z = p.x * sinY + p.z * cosY;
      let y = p.y;

      // Rotate around X axis
      const y2 = y * cosX - z * sinX;
      const z2 = y * sinX + z * cosX;

      // Perspective projection
      const scale = 300 / (z2 + 10);
      return {
        x: width / 2 + x * scale,
        y: height / 2 - y2 * scale,
        z: z2
      };
    };

    const projectedPoints = points.map(project);

    // Draw triangles (2-simplices) first (background)
    if (showTriangles) {
      simplices
        .filter(s => s.vertices.length === 3 && s.filtration <= filtrationThreshold)
        .forEach(simplex => {
          const [i, j, k] = simplex.vertices;
          const p1 = projectedPoints[i];
          const p2 = projectedPoints[j];
          const p3 = projectedPoints[k];

          // Calculate average depth (could be used for sorting in future)
          const _avgZ = (p1.z + p2.z + p3.z) / 3;
          void _avgZ; // Suppress unused variable warning

          // Opacity based on filtration value (normalized)
          const maxFilt = Math.max(...simplices.map(s => s.filtration));
          const opacity = 1 - (simplex.filtration / maxFilt) * 0.5;

          ctx.fillStyle = `rgba(59, 130, 246, ${opacity * 0.3})`;
          ctx.strokeStyle = `rgba(59, 130, 246, ${opacity * 0.5})`;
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
      simplices
        .filter(s => s.vertices.length === 2 && s.filtration <= filtrationThreshold)
        .forEach(simplex => {
          const [i, j] = simplex.vertices;
          const p1 = projectedPoints[i];
          const p2 = projectedPoints[j];

          // Color based on filtration
          const maxFilt = Math.max(...simplices.filter(s => s.vertices.length === 2).map(s => s.filtration));
          const t = simplex.filtration / maxFilt;
          const r = Math.floor(59 + (139 - 59) * t);
          const g = Math.floor(130 + (92 - 130) * t);
          const b = Math.floor(246 + (246 - 246) * t);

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
      projectedPoints.forEach((p, i) => {
        // Draw point shadow
        ctx.fillStyle = 'rgba(0, 0, 0, 0.3)';
        ctx.beginPath();
        ctx.arc(p.x + 2, p.y + 2, 6 + points[i].weight, 0, Math.PI * 2);
        ctx.fill();

        // Draw point
        const gradient = ctx.createRadialGradient(p.x, p.y, 0, p.x, p.y, 6 + points[i].weight);
        gradient.addColorStop(0, '#8b5cf6');
        gradient.addColorStop(1, '#6d28d9');
        ctx.fillStyle = gradient;
        ctx.beginPath();
        ctx.arc(p.x, p.y, 6 + points[i].weight, 0, Math.PI * 2);
        ctx.fill();

        // Draw outline
        ctx.strokeStyle = '#a78bfa';
        ctx.lineWidth = 2;
        ctx.stroke();

        // Draw label
        ctx.fillStyle = '#f1f5f9';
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
    ctx.strokeStyle = '#ef4444';
    ctx.beginPath();
    ctx.moveTo(origin.x, origin.y);
    ctx.lineTo(xAxis.x, xAxis.y);
    ctx.stroke();

    // Y axis (green)
    ctx.strokeStyle = '#22c55e';
    ctx.beginPath();
    ctx.moveTo(origin.x, origin.y);
    ctx.lineTo(yAxis.x, yAxis.y);
    ctx.stroke();

    // Z axis (blue)
    ctx.strokeStyle = '#3b82f6';
    ctx.beginPath();
    ctx.moveTo(origin.x, origin.y);
    ctx.lineTo(zAxis.x, zAxis.y);
    ctx.stroke();
  }, [points, simplices, rotation, showVertices, showEdges, showTriangles, filtrationThreshold]);

  const handleMouseDown = (e: React.MouseEvent) => {
    setIsDragging(true);
    setLastMouse({ x: e.clientX, y: e.clientY });
  };

  const handleMouseMove = (e: React.MouseEvent) => {
    if (!isDragging) return;

    const dx = e.clientX - lastMouse.x;
    const dy = e.clientY - lastMouse.y;

    setRotation(prev => ({
      x: prev.x + dy * 0.01,
      y: prev.y + dx * 0.01
    }));

    setLastMouse({ x: e.clientX, y: e.clientY });
  };

  const handleMouseUp = () => {
    setIsDragging(false);
  };

  return (
    <canvas
      ref={canvasRef}
      width={800}
      height={600}
      className="border border-slate-600 rounded-lg cursor-grab active:cursor-grabbing"
      onMouseDown={handleMouseDown}
      onMouseMove={handleMouseMove}
      onMouseUp={handleMouseUp}
      onMouseLeave={handleMouseUp}
    />
  );
}
