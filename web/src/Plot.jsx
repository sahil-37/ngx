import { useEffect, useRef } from "react";
import Plotly from "plotly.js-dist-min";
import { baseLayout } from "./theme";

// Thin wrapper: Plotly.react on every change, purge on unmount. Hover tooltips are on by default.
export default function Plot({ data, layout = {}, height = 320, ariaLabel }) {
  const ref = useRef(null);
  useEffect(() => {
    if (!ref.current) return;
    Plotly.react(ref.current, data, { ...baseLayout(layout), height },
      { displaylogo: false, responsive: true, modeBarButtonsToRemove: ["lasso2d", "select2d"] });
  }, [data, layout, height]);
  useEffect(() => () => { if (ref.current) Plotly.purge(ref.current); }, []);
  return <div ref={ref} role="img" aria-label={ariaLabel} style={{ width: "100%" }} />;
}
