import { Slot } from '@radix-ui/react-slot';
import { cva, type VariantProps } from 'class-variance-authority';
import { forwardRef, type ButtonHTMLAttributes } from 'react';
import { cn } from '../../lib/utils';

const buttonVariants = cva('inline-flex min-h-8 items-center justify-center gap-1.5 rounded-md border px-3 py-1 text-sm font-medium', {
  variants: {
    variant: {
      primary: 'border-accent bg-accent text-accent-ink',
      secondary: 'border-border-strong bg-surface text-ink',
      danger: 'border-status-failed bg-surface text-status-failed',
      ghost: 'border-transparent bg-transparent text-ink-muted',
    },
    size: { default: 'min-h-8', sm: 'min-h-6 px-2 text-xs', icon: 'size-8 p-0' },
  },
  defaultVariants: { variant: 'secondary', size: 'default' },
});

export interface ButtonProps extends ButtonHTMLAttributes<HTMLButtonElement>, VariantProps<typeof buttonVariants> {
  asChild?: boolean;
}

export const Button = forwardRef<HTMLButtonElement, ButtonProps>(function Button(
  { className, variant, size, asChild = false, ...props }, ref,
) {
  const Comp = asChild ? Slot : 'button';
  return <Comp className={cn(buttonVariants({ variant, size }), className)} ref={ref} {...props} />;
});
