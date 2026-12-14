import { Check, Copy } from 'lucide-react';
import { useState } from 'react';
import { toast } from 'sonner';
import { Button } from '../ui/button';

export function DigestCopy({
  value,
  label = 'SHA-256',
  full = false,
  showLabel = false,
}: {
  value: string;
  label?: string;
  full?: boolean;
  showLabel?: boolean;
}) {
  const [copied, setCopied] = useState(false);
  const copy = async () => {
    try {
      await navigator.clipboard.writeText(value);
    } catch {
      toast.error('Clipboard unavailable. Could not copy the value.');
      return;
    }
    setCopied(true);
    toast.success(`${label} copied`);
    window.setTimeout(() => setCopied(false), 1_500);
  };
  return (
    <span className="inline-flex min-w-0 items-center gap-1.5">
      {showLabel ? (
        <span className="text-xs text-ink-muted">{label}</span>
      ) : (
        <span className="sr-only">{label}: </span>
      )}
      <code className={`metric-chip ${full ? 'min-w-0 [overflow-wrap:anywhere]' : 'truncate'}`} title={value}>
        {full ? value : `${value.slice(0, 12)}…`}
      </code>
      <Button variant="ghost" size="icon" className="size-6 min-h-6 shrink-0" onClick={() => void copy()} aria-label={`Copy ${label}`}>
        {copied ? <Check aria-hidden="true" size={13} className="text-status-published" /> : <Copy aria-hidden="true" size={13} />}
      </Button>
    </span>
  );
}
