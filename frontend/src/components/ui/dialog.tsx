import { X } from 'lucide-react';
import { createContext, useContext, useEffect, useId, useRef, type ComponentProps, type ReactNode } from 'react';
import { createPortal } from 'react-dom';
import { cn } from '../../lib/utils';

const DialogContext = createContext<{ open: boolean; onOpenChange: (open: boolean) => void; titleId: string } | null>(null);

export function Dialog({ open, onOpenChange, children }: { open: boolean; onOpenChange: (open: boolean) => void; children: ReactNode }) {
  const titleId = useId();
  return <DialogContext.Provider value={{ open, onOpenChange, titleId }}>{children}</DialogContext.Provider>;
}

export function DialogContent({ className, children, ...props }: ComponentProps<'div'>) {
  const context = useContext(DialogContext);
  const ref = useRef<HTMLDivElement>(null);
  const onOpenChangeRef = useRef(context?.onOpenChange);
  onOpenChangeRef.current = context?.onOpenChange;

  useEffect(() => {
    if (!context?.open || !ref.current) return;
    const previous = document.activeElement instanceof HTMLElement ? document.activeElement : null;
    const element = ref.current;
    const selector = 'button:not(:disabled), a[href], input:not(:disabled), select:not(:disabled), textarea:not(:disabled), [tabindex]:not([tabindex="-1"])';
    element.querySelector<HTMLElement>(selector)?.focus();
    const keydown = (event: KeyboardEvent) => {
      if (event.key === 'Escape') onOpenChangeRef.current?.(false);
      if (event.key !== 'Tab') return;
      const focusable = Array.from(element.querySelectorAll<HTMLElement>(selector));
      if (focusable.length === 0) return;
      const first = focusable[0];
      const last = focusable[focusable.length - 1];
      if (event.shiftKey && document.activeElement === first) { event.preventDefault(); last.focus(); }
      else if (!event.shiftKey && document.activeElement === last) { event.preventDefault(); first.focus(); }
    };
    element.addEventListener('keydown', keydown);
    return () => { element.removeEventListener('keydown', keydown); previous?.focus(); };
  }, [context?.open]);

  if (!context?.open) return null;
  const labelledBy = props['aria-label'] ? undefined : (props['aria-labelledby'] ?? context.titleId);
  return createPortal(
    <div className="fixed inset-0 z-40 grid place-items-center p-4">
      <div className="absolute inset-0 bg-canvas/80" aria-hidden="true" onClick={() => context.onOpenChange(false)} />
      <div ref={ref} role="dialog" aria-modal="true" aria-labelledby={labelledBy} className={cn('relative z-50 max-h-[85vh] w-[min(36rem,calc(100vw-2rem))] overflow-auto rounded-md border border-border-strong bg-surface p-4 text-ink shadow-lg', className)} {...props}>
        {children}
        <button className="absolute right-3 top-3 inline-flex size-6 items-center justify-center rounded-md" onClick={() => context.onOpenChange(false)} aria-label="Close dialog"><X aria-hidden="true" size={16} /></button>
      </div>
    </div>,
    document.body,
  );
}

export function DialogTitle({ id, ...props }: ComponentProps<'h2'>) {
  const context = useContext(DialogContext);
  return <h2 id={id ?? context?.titleId} className="m-0 pr-8 text-base font-semibold" {...props} />;
}

export function DialogDescription(props: ComponentProps<'div'>) {
  return <div {...props} />;
}
