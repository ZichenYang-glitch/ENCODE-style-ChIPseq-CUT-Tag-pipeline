// @vitest-environment node
import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';

const css = readFileSync(new URL('./index.css', import.meta.url), 'utf8');

function colors(block: string): Record<string, string> {
  return Object.fromEntries([...block.matchAll(/(--hw-[\w-]+):\s*(#[0-9a-f]{6})/g)].map((match) => [match[1], match[2]]));
}

function luminance(hex: string): number {
  const values = [1, 3, 5].map((offset) => parseInt(hex.slice(offset, offset + 2), 16) / 255)
    .map((value) => value <= 0.04045 ? value / 12.92 : ((value + 0.055) / 1.055) ** 2.4);
  return 0.2126 * values[0] + 0.7152 * values[1] + 0.0722 * values[2];
}

function contrast(left: string, right: string): number {
  const [light, dark] = [luminance(left), luminance(right)].sort((a, b) => b - a);
  return (light + 0.05) / (dark + 0.05);
}

describe('Lab Day / Dark Room WCAG AA tokens', () => {
  const themes = [
    colors(css.split(':root, [data-theme="lab-day"]')[1].split('}')[0]),
    colors(css.split('[data-theme="dark-room"]')[1].split('}')[0]),
  ];

  it.each(themes.map((theme, index) => [index === 0 ? 'Lab Day' : 'Dark Room', theme] as const))(
    '%s keeps body and status text at least 4.5:1 across surface, inset and selected backgrounds',
    (_name, theme) => {
      for (const bg of ['--hw-surface', '--hw-inset', '--hw-selected']) {
        for (const key of ['--hw-ink', '--hw-muted', '--hw-published', '--hw-cached', '--hw-running', '--hw-failed', '--hw-filtered', '--hw-reconciling', '--hw-unassigned']) {
          expect(contrast(theme[key], theme[bg]), `${key} on ${bg}`).toBeGreaterThanOrEqual(4.5);
        }
      }
    },
  );

  it.each(themes.map((theme, index) => [index === 0 ? 'Lab Day' : 'Dark Room', theme] as const))(
    '%s keeps focus, controls, solid buttons, and semantic tinted surfaces WCAG AA compliant',
    (_name, theme) => {
      expect(contrast(theme['--hw-focus'], theme['--hw-surface'])).toBeGreaterThanOrEqual(3);
      expect(contrast(theme['--hw-border-strong'], theme['--hw-surface'])).toBeGreaterThanOrEqual(3);
      expect(contrast(theme['--hw-accent-ink'], theme['--hw-accent'])).toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-accent-ink'], theme['--hw-accent-hover'])).toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-danger-solid-ink'], theme['--hw-danger-solid'])).toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-failed'], theme['--hw-tint-failed']), 'failed on tint').toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-filtered'], theme['--hw-tint-filtered']), 'filtered on tint').toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-published'], theme['--hw-tint-published']), 'published on tint').toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-cached'], theme['--hw-tint-cached']), 'cached on tint').toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-running'], theme['--hw-tint-running']), 'running on tint').toBeGreaterThanOrEqual(4.5);
      expect(contrast(theme['--hw-reconciling'], theme['--hw-tint-reconciling']), 'reconciling on tint').toBeGreaterThanOrEqual(4.5);
    },
  );
});
