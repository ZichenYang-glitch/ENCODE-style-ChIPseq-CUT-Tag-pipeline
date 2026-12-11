package run

import (
	"io/fs"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
)

// RetainedProjection derives the same rows as publication from a verified,
// pinned generation. Its identity and prune evidence come from the control DB.
func RetainedProjection(results Volume, p Publication, pin *bundle.Pin, pruned map[string]string) (Generation, error) {
	if !p.valid() {
		return Generation{}, fs.ErrInvalid
	}
	if err := pin.VerifyRetained(p.Previous, p.Digest, pruned); err != nil {
		return Generation{}, err
	}
	return readProjection(results, "runs/"+p.Run+"/generations/"+p.ID, p)
}
