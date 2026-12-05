import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";

// Dev: the UI calls /api/*, proxied to the FastAPI server (uvicorn api.app:app --port 8000).
// Prod: `npm run build` -> web/dist, served by FastAPI at /, API on the same origin.
export default defineConfig({
  plugins: [react()],
  server: {
    port: 5173,
    proxy: {
      "/api": { target: "http://127.0.0.1:8000", rewrite: (p) => p.replace(/^\/api/, "") },
    },
  },
});
