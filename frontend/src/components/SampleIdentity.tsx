import { Check, Copy } from 'lucide-react';
import { useState } from 'react';
import { Button } from './ui/button';

export function SampleIdentity({ sampleId, className }: { sampleId: string; className?: string }) {
  const [copied, setCopied] = useState(false);
  const copy = async () => {
    await navigator.clipboard.writeText(sampleId);
    setCopied(true);
    window.setTimeout(() => setCopied(false), 1_500);
  };
  return (
    <span className={className ? `inline-flex items-center gap-1 ${className}` : 'inline-flex items-center gap-1'}>
      <code className="metric whitespace-pre" title={`${sampleId.length} UTF-16 code units; whitespace preserved`}>{JSON.stringify(sampleId)}</code>
      <Button variant="ghost" size="icon" className="size-6 min-h-6" onClick={() => void copy()} aria-label={`Copy sample ID ${JSON.stringify(sampleId)}`}>
        {copied ? <Check aria-hidden="true" size={13} /> : <Copy aria-hidden="true" size={13} />}
      </Button>
    </span>
  );
}
