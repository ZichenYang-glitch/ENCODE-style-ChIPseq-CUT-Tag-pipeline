package sqlite

import (
	"context"
	"crypto/rand"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"strconv"
	"strings"
)

// A reader outlives request cancellation and has no TTL. Reap only on
// positive evidence of exit, including reboot or PID reuse in our namespace.
func processStart(pid int) (string, error) {
	data, err := os.ReadFile(fmt.Sprintf("/proc/%d/stat", pid))
	if err != nil {
		return "", err
	}
	end := strings.LastIndexByte(string(data), ')')
	fields := strings.Fields(string(data[end+1:]))
	if end < 0 || len(fields) < 20 {
		return "", fs.ErrInvalid
	}
	return fields[19], nil
}
func (s *Store) ReaderHolder() string { return s.readerHolder }
func (s *Store) startReaders(ctx context.Context) error {
	bootBytes, err := os.ReadFile("/proc/sys/kernel/random/boot_id")
	if err != nil {
		return err
	}
	boot := strings.TrimSpace(string(bootBytes))
	ns, err := os.Readlink("/proc/self/ns/pid")
	if err != nil {
		return err
	}
	pid := os.Getpid()
	start, err := processStart(pid)
	if err != nil {
		return err
	}
	s.readerHolder = fmt.Sprintf("reader/%s/%s/%d/%s/%s", boot, ns, pid, start, rand.Text())
	return s.write(ctx, func(q *Queries) error {
		holders, err := projection(ctx, q, "SELECT DISTINCT holder_ref FROM generation_pins WHERE kind='reader'")
		if err != nil {
			return err
		}
		for _, row := range holders {
			holder := row["holder_ref"].(string)
			parts := strings.Split(holder, "/")
			if len(parts) != 6 || parts[0] != "reader" {
				continue
			}
			dead := parts[1] != boot
			if !dead && parts[2] == ns {
				pid, err := strconv.Atoi(parts[3])
				if err != nil || pid <= 0 {
					continue
				}
				ticks, err := processStart(pid)
				dead = errors.Is(err, fs.ErrNotExist) || err == nil && ticks != parts[4]
			}
			if dead {
				if _, err := q.db.ExecContext(ctx, "DELETE FROM generation_pins WHERE kind='reader' AND holder_ref=?", holder); err != nil {
					return err
				}
			}
		}
		return nil
	})
}
