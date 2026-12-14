import { Slot } from '@radix-ui/react-slot';
import { cva, type VariantProps } from 'class-variance-authority';
import { forwardRef, type ButtonHTMLAttributes } from 'react';
import { cn } from '../../lib/utils';

const buttonVariants = cva(
  'inline-flex max-w-full items-center justify-center gap-1.5 rounded-[9px] px-3 py-1.5 text-[13px] font-medium transition-colors duration-150 active:translate-y-[0.5px] disabled:active:translate-y-0 [&>svg]:shrink-0',
  {
    variants: {
      variant: {
        primary: 'bg-accent text-accent-ink hover:bg-accent-hover',
        secondary: 'bg-surface-inset text-ink hover:bg-surface-hover',
        danger: 'text-status-failed hover:bg-[var(--hw-tint-failed)]',
        dangerSolid: 'bg-danger-solid text-danger-solid-ink hover:opacity-90',
        ghost: 'bg-transparent text-ink-muted hover:bg-surface-inset hover:text-ink',
      },
      size: {
        default: 'min-h-9',
        sm: 'min-h-8 px-2.5 py-1 text-[12.5px]',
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
