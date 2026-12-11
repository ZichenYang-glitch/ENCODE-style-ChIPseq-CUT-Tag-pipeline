import { useState } from 'react';
import { useQuery } from '@tanstack/react-query';
import { listRunLogs } from '../../api/generated/runs/runs';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';

export function LogReader({ runId, taskKey, artifactId, onClose }: { runId: string; taskKey: string; artifactId: string; onClose: () => void }) {
  const [cursor, setCursor] = useState<string | undefined>();
  const [chunks, setChunks] = useState<{ cursor: string; text: string }[]>([]);
  const query = useQuery({
    queryKey: ['run-log', runId, artifactId, cursor],
    queryFn: async () => {
      const response = await listRunLogs(runId, { artifact_id: artifactId, stream_name: '.command.err', cursor, limit: 1_000 });
      setChunks((current) => cursor ? [...current, ...response.chunks] : response.chunks);
      return response;
    },
  });
  return (
    <Dialog open onOpenChange={(open) => { if (!open) onClose(); }}>
      <DialogContent className="w-[min(72rem,calc(100vw-2rem))]">
        <DialogTitle>Log · {taskKey}</DialogTitle>
        <DialogDescription className="mt-1 text-xs text-ink-muted">Second click · server artifact/log reference · cursor resume · no workdir, environment, or inferred sample identity</DialogDescription>
        {query.isError && <p role="alert" className="notice notice-error">Log read failed. Resume from the last confirmed cursor; do not infer task state from missing logs.</p>}
        <pre className="code-box mt-3 max-h-[55vh] min-h-48 whitespace-pre-wrap" aria-label="Full task log">{chunks.map((chunk) => chunk.text).join('') || (query.isPending ? 'Loading log…' : 'No log bytes returned.')}</pre>
        <div className="mt-3 flex items-center justify-between gap-2"><span className="metric text-xs text-ink-muted">{chunks.length} chunk(s) · next_cursor={query.data?.next_cursor ?? 'null'}</span><div className="flex gap-2">{query.data?.next_cursor && <Button onClick={() => setCursor(query.data?.next_cursor ?? undefined)}>Load next cursor</Button>}<Button variant="primary" onClick={onClose}>Close log</Button></div></div>
      </DialogContent>
    </Dialog>
  );
}
