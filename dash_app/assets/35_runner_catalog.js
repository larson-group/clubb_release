(function () {
  "use strict";
  function nextRequest(previous, changes) {
    return Object.assign({}, previous, changes, {revision: ((previous || {}).revision || 0) + 1});
  }
  window.clubbRunnerCatalog = {
    runtimeRequest: function (refresh, environment, previous) {
      refresh = Number(refresh) || 0;
      const revision = Number((environment || {}).revision) || 0;
      if (!previous || refresh !== previous.refresh) {
        return nextRequest(previous, {kind: "inventory", refresh: refresh, environment: revision});
      }
      if (revision !== previous.environment) {
        return nextRequest(previous, {kind: "environment", environment: revision});
      }
      return window.dash_clientside.no_update;
    },
    catalogRequest: function (refresh, jobs, mounted, previous) {
      refresh = Number(refresh) || 0;
      const record = (jobs || {}).compile || {};
      const job = record.job || {};
      const completion = JSON.stringify([record.state || "", job.pid, job.start_time]);
      if (!previous || refresh !== previous.refresh) {
        return nextRequest(previous, {refresh: refresh, completion: completion});
      }
      if (!mounted && ["finished", "failed", "error", "cancelled", "stopped"].includes(record.state) &&
          completion !== previous.completion) {
        return nextRequest(previous, {completion: completion});
      }
      return window.dash_clientside.no_update;
    },
    compileState: function (jobs, previous) {
      const record = (jobs || {}).compile || {};
      const next = {compile: {state: record.state || "", job: record.job || null}};
      if (record.rebuild_progress) next.compile.progress = record.rebuild_progress;
      return JSON.stringify(next) === JSON.stringify(previous) ? window.dash_clientside.no_update : next;
    },
  };
})();
