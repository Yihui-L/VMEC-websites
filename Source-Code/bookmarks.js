const vmecBookmarks = {
  "mgrid": "changes.html#mgrid",
  "title-mgrid": "changes.html#title-mgrid",
  "vacuum-update": "changes.html#vacuum-update",
  "title-vacuum-update": "changes.html#title-vacuum-update",
  "convergence": "changes.html#convergence",
  "title-convergence": "changes.html#title-convergence",
  "flux-endpoints": "changes.html#flux-endpoints",
  "title-flux-endpoints": "changes.html#title-flux-endpoints",
  "current-spectrum": "changes.html#current-spectrum",
  "title-current-spectrum": "changes.html#title-current-spectrum",
  "solver-options": "solver.html#solver-options",
  "title-solver-options": "solver.html#title-solver-options",
  "wout-restart": "solver.html#wout-restart",
  "title-wout-restart": "solver.html#title-wout-restart",
  "fourier-openmp": "parallel.html#fourier-openmp",
  "title-fourier-openmp": "parallel.html#title-fourier-openmp",
  "nestor": "parallel.html#nestor",
  "title-nestor": "parallel.html#title-nestor",
  "mpi-reduction": "parallel.html#mpi-reduction",
  "title-mpi-reduction": "parallel.html#title-mpi-reduction",
  "cpu-launch": "parallel.html#cpu-launch",
  "title-cpu-launch": "parallel.html#title-cpu-launch",
  "timing": "parallel.html#timing",
  "title-timing": "parallel.html#title-timing",
  "input": "parameters.html#input",
  "title-input": "parameters.html#title-input",
  "additional-lyh-parameters": "parameters.html#additional-lyh-parameters",
  "content": "#main"
};
function restoreBookmark() {
  const target = vmecBookmarks[location.hash.slice(1)];
  if (typeof target === "string") location.replace(target);
}
window.addEventListener("hashchange", restoreBookmark);
restoreBookmark();
