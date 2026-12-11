import { Check, Copy } from 'lucide-react';
import { useState } from 'react';
import { toast } from 'sonner';
import { Button } from '../ui/button';

export function DigestCopy({ value, label = 'SHA-256', full = false }: { value: string; label?: string; full?: boolean }) {
  const [copied, setCopied] = useState(false);
  const copy = async () => {
    await navigator.clipboard.writeText(value);
    setCopied(true);
    toast.success(`${label} copied`);
    window.setTimeout(() => setCopied(false), 1_500);
  };
  return (
    <span className="inline-flex min-w-0 items-center gap-1">
      <span className="sr-only">{label}: </span>
      <code className="metric truncate" title={value}>{full ? value : `${value.slice(0, 12)}…`}</code>
      <Button variant="ghost" size="icon" className="size-6 min-h-6" onClick={() => void copy()} aria-label={`Copy ${label}`}>
        {copied ? <Check aria-hidden="true" size={13} /> : <Copy aria-hidden="true" size={13} />}
      </Button>
    </span>
  );
}
