package auth

import (
	"crypto/pbkdf2"
	"crypto/rand"
	"crypto/sha256"
	"crypto/subtle"
	"encoding/base64"
	"errors"
	"regexp"
	"strings"
)

var ErrPassword = errors.New("password length outside accepted bounds")

var loginName = regexp.MustCompile(`^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$`)

// ValidUsername applies to new accounts. Legacy bootstrap names must still be addressable.
func ValidUsername(name string) bool { return loginName.MatchString(name) }

const hashFormat = "pbkdf2-sha256-600000"

func passwordKey(password string, salt []byte) []byte {
	key, _ := pbkdf2.Key(sha256.New, password, salt, 600000, 32)
	return key
}
func HashPassword(password string) (string, error) {
	if len(password) < 8 || len(password) > 1024 {
		return "", ErrPassword
	}
	salt := make([]byte, 16)
	_, _ = rand.Read(salt)
	enc := base64.RawStdEncoding
	return hashFormat + "$" + enc.EncodeToString(salt) + "$" + enc.EncodeToString(passwordKey(password, salt)), nil
}
func VerifyPassword(stored, password string) bool {
	if len(password) > 1024 {
		return false
	}
	parts := strings.Split(stored, "$")
	salt, key := make([]byte, 16), make([]byte, 32)
	valid := false
	if len(parts) == 3 && parts[0] == hashFormat {
		s, e := base64.RawStdEncoding.Strict().DecodeString(parts[1])
		k, f := base64.RawStdEncoding.Strict().DecodeString(parts[2])
		if e == nil && f == nil && len(s) == 16 && len(k) == 32 {
			salt, key, valid = s, k, true
		}
	}
	// An unknown login incurs the same derivation as a valid stored hash.
	return subtle.ConstantTimeCompare(passwordKey(password, salt), key) == 1 && valid
}
