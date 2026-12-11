import type { HTMLAttributes, ReactNode } from 'react';
import { cn } from '../../lib/utils';

export function Panel({ className, ...props }: HTMLAttributes<HTMLElement>) {
  return <section className={cn('panel', className)} {...props} />;
}

export function PanelHeader({ title, actions, children }: { title: string; actions?: ReactNode; children?: ReactNode }) {
  return (
    <header className="panel-header">
      <div className="min-w-0">
        <h2 className="panel-title">{title}</h2>
        {children}
      </div>
      {actions && <div className="flex flex-wrap items-center gap-2">{actions}</div>}
    </header>
  );
}
