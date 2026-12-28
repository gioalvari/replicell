import { useId, useSyncExternalStore } from "react";
import { fmt, niceTicks, tickDecimals } from "../format";
import type { Expected } from "../types";

interface Props {
  estimate: number;
  ciLow: number;
  ciHigh: number;
  expected: Expected;
  label: string;
  method?: string;
}

// Narrow layout via matchMedia, per https://react.dev/reference/react/useSyncExternalStore
const NARROW = "(max-width: 40rem)";
function subscribe(cb: () => void) {
  const m = window.matchMedia(NARROW);
  m.addEventListener("change", cb);
  return () => m.removeEventListener("change", cb);
}
const getNarrow = () => window.matchMedia(NARROW).matches;
const getServerNarrow = () => false;

/**
 * Single-estimate effect plot on a linear scale that always contains zero
 * and both interval ends. The expected side of zero is lightly shaded.
 */
export function EffectPlot({ estimate, ciLow, ciHigh, expected, label, method = "robust" }: Props) {
  const uid = useId();
  const narrow = useSyncExternalStore(subscribe, getNarrow, getServerNarrow);
  const lo = Math.min(0, ciLow, estimate);
  const hi = Math.max(0, ciHigh, estimate);
  const pad = (hi - lo || 1) * 0.08;
  const ticks = niceTicks(lo - pad, hi + pad, narrow ? 4 : 6);
  const t0 = ticks[0] ?? lo;
  const t1 = ticks[ticks.length - 1] ?? hi;
  const d = tickDecimals(ticks);
  const W = narrow ? 340 : 680, L = narrow ? 14 : 24, R = narrow ? 14 : 24, top = 34, yMid = 74, yAxis = 112, H = 140;
  const sx = (x: number) => L + ((x - t0) / (t1 - t0)) * (W - L - R);
  const z = sx(0);
  const shadeX = expected === "positive" ? z : L;
  const shadeW = expected === "positive" ? W - R - z : z - L;
  const cueRoom = expected === "positive" ? W - R - z : z - L;
  const room = 140; // approx. width of the cue text
  const cueAnchor = expected === "positive" ? (cueRoom > room ? "start" : "end") : cueRoom > room ? "end" : "start";
  const cueX = expected === "positive" ? (cueRoom > room ? z + 8 : W - R - 4) : cueRoom > room ? z - 8 : L + 4;
  const cueText = expected === "positive" ? "expected direction →" : "← expected direction";
  const desc = `Estimate ${fmt(estimate)}, 95% confidence interval ${fmt(ciLow)} to ${fmt(ciHigh)}. Zero marks no difference. The expected direction is ${expected === "positive" ? "above" : "below"} zero.`;

  return (
    <figure className="effect" data-testid="effect-plot">
      <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-labelledby={`${uid}-t ${uid}-d`}>
        <title id={`${uid}-t`}>{label}</title>
        <desc id={`${uid}-d`}>{desc}</desc>
        <rect className="effect__shade" x={shadeX} y={top - 14} width={Math.max(0, shadeW)} height={yAxis - top + 14} />
        <text className="effect__cue" x={cueX} y={top - 2} textAnchor={cueAnchor}>{cueText}</text>
        {ticks.map((t) => (
          <g key={t}>
            <line className="effect__grid" x1={sx(t)} x2={sx(t)} y1={top} y2={yAxis} />
            <line className="effect__axis" x1={sx(t)} x2={sx(t)} y1={yAxis} y2={yAxis + 5} />
            <text className="effect__tick" x={sx(t)} y={yAxis + 20} textAnchor="middle">{fmt(t, d)}</text>
          </g>
        ))}
        <line className="effect__axis" x1={L} x2={W - R} y1={yAxis} y2={yAxis} />
        <line className="effect__zero" x1={z} x2={z} y1={top - 14} y2={yAxis} />
        <line className="effect__ci" x1={sx(ciLow)} x2={sx(ciHigh)} y1={yMid} y2={yMid} />
        <line className="effect__ci" x1={sx(ciLow)} x2={sx(ciLow)} y1={yMid - 8} y2={yMid + 8} />
        <line className="effect__ci" x1={sx(ciHigh)} x2={sx(ciHigh)} y1={yMid - 8} y2={yMid + 8} />
        <rect className="effect__est" x={sx(estimate) - 7} y={yMid - 7} width={14} height={14} transform={`rotate(45 ${sx(estimate)} ${yMid})`} />
      </svg>
      <p className="effect__label" aria-hidden="true">{label}</p>
      <figcaption>
        Diamond: estimate. Bar: two-sided nominal 95% confidence interval ({method}). Dashed line: zero. Shaded side: the direction the signature predicts.
      </figcaption>
    </figure>
  );
}
