import { useEffect, useState } from "react";
import Applications from "./pages/Applications";
import Benchmark from "./pages/Benchmark";
import Challenges from "./pages/Challenges";
import Deconvolve from "./pages/Deconvolve";
import Dna from "./pages/Dna";
import Jobs from "./pages/Jobs";
import Learn from "./pages/Learn";

const PAGES = [
  ["learn", "Learn", Learn],
  ["challenges", "Challenges", Challenges],
  ["applications", "Applications", Applications],
  ["dna", "DNA", Dna],
  ["benchmark", "Benchmark", Benchmark],
  ["deconvolve", "Deconvolve", Deconvolve],
  ["jobs", "Jobs", Jobs],
];

const route = () => (window.location.hash.replace(/^#\/?/, "") || "learn").split("?")[0];

export default function App() {
  const [page, setPage] = useState(route());
  useEffect(() => {
    const on = () => setPage(route());
    window.addEventListener("hashchange", on);
    return () => window.removeEventListener("hashchange", on);
  }, []);
  const Current = (PAGES.find((p) => p[0] === page) || PAGES[0])[2];
  return (
    <>
      <header className="topbar">
        <a className="brand" href="#/learn">ngx <span>deconvolution workbench</span></a>
        <nav>
          {PAGES.map(([id, label]) => (
            <a key={id} href={`#/${id}`} className={page === id ? "active" : ""} aria-current={page === id ? "page" : undefined}>{label}</a>
          ))}
        </nav>
      </header>
      <main><Current /></main>
    </>
  );
}
