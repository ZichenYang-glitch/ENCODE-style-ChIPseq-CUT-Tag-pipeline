import { Slot } from '@radix-ui/react-slot';
import { cva, type VariantProps } from 'class-variance-authority';
import { forwardRef, type ButtonHTMLAttributes } from 'react';
import { cn } from '../../lib/utils';

const buttonVariants = cva(
  'inline-flex min-h-8 items-center justify-center gap-1.5 rounded-md border px-3 py-1 text-sm font-medium transition-colors duration-150 active:translate-y-[0.5px] disabled:active:translate-y-0',
  {
    variants: {
      variant: {
        primary: 'border-accent bg-accent text-accent-ink hover:border-accent-hover hover:bg-accent-hover',
        secondary: 'border-border-strong bg-surface text-ink hover:bg-surface-inset',
        danger: 'border-status-failed bg-surface text-status-failed hover:bg-[var(--hw-tint-failed)]',
        dangerSolid: 'border-danger-solid bg-danger-solid text-danger-solid-ink hover:opacity-90',
        ghost: 'border-transparent bg-transparent text-ink-muted hover:bg-surface-inset hover:text-ink',
      },
      size: {
        default: 'min-h-8',
        sm: 'min-h-7 px-2.5 text-xs',
        icon: 'size-8 p-0',
      },
    },
    defaultVariants: { variant: 'secondary', size: 'default' },
  },
);

export interface ButtonProps extends ButtonHTMLAttributes<HTMLButtonElement>, VariantProps<typeof buttonVariants> {
  asChild?: boolean;
}

export const Button = forwardRef<HTMLButtonElement, ButtonProps>(function Button(
  { className, variant, size, asChild = false, ...props }, ref,
) {
  const Comp = asChild ? Slot : 'button';
  return <Comp className={cn(buttonVariants({ variant, size }), className)} ref={ref} {...props} />;
});
